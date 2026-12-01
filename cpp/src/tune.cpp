#include "cv_cost.hpp"
#include "review_cache.hpp"
#include "workflow.hpp"
#include <numeric>
namespace fsb {
template <class F> auto checked_fold_kernel(F assemble) {
  try {
    return assemble();
  } catch (const CertificationUnavailable &) {
    throw;
  } catch (const std::runtime_error &ex) {
    throw InvalidKernel(ex.what());
  }
}
Search evaluate_menu(
    const Table &menu, const FitOptions &options, const ScoreRule &rule,
    bool mode_b, bool strict,
    const std::function<Evaluation(double, double, const FitOptions &)>
        &evaluate) {
  auto ai = menu.col("alpha"), bi = menu.col("beta"), li = menu.col("lambda");
  require(!menu.rows.empty(), "empty weight menu");
  std::set<std::tuple<double, double, double>> seen;
  Search result;
  for (auto &row : menu.rows) {
    double a = number(row[ai]), b = number(row[bi]), lambda = number(row[li]);
    require(lambda > 0 && (!strict || (a >= 0 && b >= 0 && a + b <= 1)),
            "invalid menu configuration");
    if (mode_b && b == 0)
      a = 0;
    if (!seen.emplace(a, b, lambda).second)
      continue;
    auto opt = options;
    opt.lambda = lambda;
    auto ev = evaluate(a, b, opt);
    if (ev.reason.empty() && std::isfinite(ev.value) &&
        (!std::isfinite(result.best) || rule.better(ev.value, result.best))) {
      result.alpha = a;
      result.beta = b;
      result.best = ev.value;
      result.best_lambda = lambda;
    }
    result.trials.push_back({"menu", a, b, std::move(ev), lambda});
  }
  result.stop = std::isfinite(result.best) ? "fixed configuration menu"
                                           : "no eligible menu configuration";
  return result;
}
Tuning tune(const Options &opt, const Table &t, const Phenotype &p,
            const Layers &layers, const fs::path &dir, PdPolicy policy,
            double cap, Timing &tm, const FitOptions &opts, Cache *cache,
            Cache *source) {
  Ids refs;
  for (auto i : p.ref)
    refs.push_back(p.ids[i]);
  double worker_cap = cap;
  Layers l;
  if (cache || opt.has("weight-menu") ||
      opt.get("omics-availability", "as-observed") == "mask-validation-omics")
    l = {{refs, {}},
         {intersect(refs, layers.g.ids), {}},
         {intersect(refs, layers.o.ids), {}}};
  else
    l = layers.subset(refs);
  const string mode = layers.mode();
  const bool identifiable =
      !l.o.ids.empty() &&
      (mode == "A" || (l.o.ids.size() < l.g.ids.size() &&
                       (mode == "B" || l.g.ids.size() < l.a.ids.size())));
  const auto availability = opt.get("omics-availability", "as-observed");
  const bool mask = availability == "mask-validation-omics";
  const bool menu = opt.has("weight-menu");
  const bool prospective = mask || menu;
  require(mask || availability == "as-observed",
          "unknown --omics-availability");
  require(
      !mask || mode != "C",
      "mask-validation-omics requires genomic coverage for every pedigree ID");
  require(!opt.has("write-cv-predictions") || prospective,
          "--write-cv-predictions requires a weight menu or masked validation");
  if (opt.has("write-cv-predictions"))
    fs::create_directory(dir / "cv_predictions");
  if (menu)
    require(!opt.has("lambda") && !opt.has("search-policy"),
            "a weight menu supplies the lambdas and search geometry");
  if (!identifiable && !prospective)
    throw TuningFailure("reference coverage degenerates: " + l.counts() +
                        "; supply fixed --alpha and --beta");
  const auto plan =
      fold_data(opt, t, p, layers, refs, dir, cap, source, availability);
  const auto &folds = plan.folds;
  const auto &truth = plan.truth;
  auto metric = plan.metric;
  auto screen = screening_options(opt, opts, menu);
  const bool screened = screen.has_value();
  FitOptions workspace_options = screened ? screen->review : opts;
  const int divisions = integer(opt.get("grid-divisions", "4"), 1);
  require(!opt.has("grid-divisions") ||
              (divisions <= 32 && !menu &&
               opt.get("search-policy", "neighborhood") == "grid"),
          "--grid-divisions requires fixed grid search and a value between 1 "
          "and 32");
  const size_t max_points = opt.get("search-policy", "neighborhood") == "grid"
                                ? (divisions + 1) * (divisions + 2) / 2
                                : 95;
  const double retained_samples =
      screened ? 8. * std::min(double(screen->probe_budget),
                               double(max_points) * folds.size() *
                                   screen->review.probes)
               : 0.;
  double checkpoint_bytes =
      screen && screen->reuse
          ? ReviewCache::maximum_bytes(max_points, folds.size(), opts)
          : 0.;
  if (checkpoint_bytes > plan.available_mib * 1048576. * .125) {
    // A numerical replay is always valid if a compact prefix doesn't fit.
    screen->reuse = false;
    checkpoint_bytes = 0;
  }
  cap = worker_cap =
      plan.available_mib - (checkpoint_bytes + retained_samples) / 1048576.;
  require(cap > 0, "paired log determinant samples exceed --memory-mb");
  const mat x = p.x.rows(p.ref);
  const vec y = p.y.elem(p.ref);
  if (!menu && opt.get("parallel", "blas") == "weights") {
    const auto workspace =
        plan_cv_workspace(layers, l, refs.size(), p.x, folds, workspace_options,
                          cache, mode, prospective, opt.has("strict-simplex"),
                          cap, integer(opt.get("threads", "1"), 1));
    worker_cap = workspace.worker_mib;
    tm.weight_workers = workspace.workers;
    write_cv_workspace(dir, workspace);
  }
  std::optional<FusionPlan> reference;
  if (!prospective && !cache &&
      std::any_of(folds.begin(), folds.end(),
                  [](const Fold &f) { return f.reason.empty(); }))
    reference.emplace(l);
  FitOptions fold_options = opts;
  fold_options.ids = &refs;
  // At most 15 grid + 40 refinement points. Bound retained history separately
  // from the numerical worker buffers; full debug events remain streamable.
  double trace_budget = std::max(1., cap * 1048576. * .04);
  fold_options.record_every =
      std::max(double(opts.log_every),
               std::ceil(double(max_points) * folds.size() * opts.max_reml *
                         sizeof(Iteration) / trace_budget));
  fold_options.memory_mb = worker_cap;
  if (screen) {
    screen->review.memory_mb = worker_cap;
    screen->review.ids = &refs;
    screen->review.record_every = fold_options.record_every;
    fold_options.max_probes = fold_options.probes;
  }
  if (screen)
    write_file(dir / "cv_precision.tsv", [&](std::ostream &o) {
      o << "phase\tinitial_probes\tmax_probes\treml_tolerance\tmax_reml_"
           "iterations\tslq_depth\tslq_tolerance\tmc_tolerance\tprobe_"
           "seed\treview_policy\treuse_requested\treuse_effective\treuse_mib\n";
      for (const auto *v : {&fold_options, &screen->review})
        o << (v == &fold_options ? "coarse" : "review") << '\t' << v->probes
          << '\t' << v->max_probes << '\t' << v->score_tol << '\t'
          << v->max_reml << '\t' << v->slq_depth << '\t' << v->slq_tol << '\t'
          << v->mc_tol << '\t' << v->seed << '\t'
          << (screen->competitive ? "competitive" : "legacy") << '\t'
          << opt.get("review-reuse", screen->competitive ? "prefix" : "off")
          << '\t' << (screen->reuse ? "prefix" : "off") << '\t'
          << checkpoint_bytes / 1048576. << '\n';
    });
  string score_policy = opt.get("score-policy", "relative");
  auto rule =
      validation_rule(metric, truth, y, score_policy, folds, opts.score_yhat);
  const size_t scorable =
      std::count_if(folds.begin(), folds.end(),
                    [](const Fold &f) { return f.reason.empty(); });
  size_t budget = integer(opt.get("retry-probes", "0"), 0), remaining = budget;
  std::unique_ptr<ReviewCache> checkpoints;
  if (screen && screen->reuse)
    checkpoints = std::make_unique<ReviewCache>(
        layers, refs, x, y, truth, folds, plan.training_omics,
        opt.has("cache") ? fs::path(opt.get("cache")) / "manifest" : fs::path{},
        availability + "|" + (cache ? "operator" : "dense") + "|" +
            opt.get("cache-storage", "auto") +
            "|blas=" + std::to_string(openblas_get_num_threads()),
        policy, fold_options, screen->review);
  auto evaluate_core = [&](double a, double b, const FitOptions &fold_options,
                           const std::vector<Fold> &folds) {
    auto settings = [&](const Fold &f) {
      FitOptions o = fold_options;
      if (checkpoints) {
        o.cv_checkpoint = checkpoints->slot(a, b, f);
        o.read_cv_checkpoint = o.record_logdet_samples;
      }
      return o;
    };
    if (prospective) {
      Evaluation ev;
      assess_folds(
          ev, folds, truth, metric, a, b,
          [&](const Fold &f, FitAudit &audit) {
            const auto *o =
                mask ? &plan.training_omics.at({f.repeat, f.fold}) : nullptr;
            Model m;
            if (cache) {
              // Calibrate over the deployment population, keeping its genomic
              // measurements and training assays identical to the external fold
              // fit.
              auto prep = checked_fold_kernel([&] {
                return cache->prepare(layers.a.ids, a, b, policy, worker_cap,
                                      o);
              });
              record_pd(ev, prep.diagnostics);
              auto op =
                  prep.restrict(refs, f.train, worker_cap,
                                solver_workspace(f.train.n_elem, refs.size(),
                                                 x.n_cols, fold_options) /
                                    1048576.,
                                feature_panel(fold_options, f.train.n_elem,
                                              refs.size(), x.n_cols));
              m = fit_operator(op, x.rows(f.train), x, y.elem(f.train),
                               settings(f), audit);
            } else {
              auto fit = [&](const Layers &all) {
                auto k = checked_fold_kernel([&] {
                  return FusionPlan(all).combine(a, b, nullptr, policy,
                                                 PdDiagnostics::tuning);
                });
                record_pd(ev, k.pd_blocks);
                return fit_dense(k.k, positions(layers.a.ids, refs), x, y,
                                 f.train, settings(f), audit);
              };
              if (o)
                m = fit(Layers{layers.a, layers.g, *o, layers.calibration});
              else
                m = fit(layers);
            }
            if (opt.has("write-cv-predictions")) {
              std::ostringstream name;
              name << std::setprecision(17) << a << "_" << b << "_"
                   << fold_options.lambda << "_r" << f.repeat << "f" << f.fold
                   << ".tsv";
              write_file(dir / "cv_predictions" / name.str(),
                         [&](std::ostream &out) {
                           out << "id\tu\tyhat\n";
                           for (auto i : f.valid)
                             out << field(refs[i]) << '\t' << m.u[i] << '\t'
                                 << m.yhat[i] << '\n';
                         });
            }
            return m;
          },
          fold_options.score_yhat);
      return ev;
    }
    if (cache) {
      Evaluation ev;
      ev.scores.resize(folds.size(), NAN);
      try {
        auto prepared = cache->prepare(refs, a, b, policy, worker_cap);
        record_pd(ev, prepared.diagnostics);
        assess_folds(
            ev, folds, truth, metric, a, b,
            [&](const Fold &f, FitAudit &audit) {
              auto op = prepared.restrict(
                  refs, f.train, worker_cap,
                  solver_workspace(f.train.n_elem, refs.size(), p.x.n_cols,
                                   fold_options) /
                      1048576.,
                  feature_panel(fold_options, f.train.n_elem, refs.size(),
                                x.n_cols));
              return fit_operator(op, x.rows(f.train), x, y.elem(f.train),
                                  settings(f), audit);
            },
            fold_options.score_yhat);
      } catch (const CertificationUnavailable &ex) {
        ev.reason = ex.what();
        ev.outcome = "uncertified";
      } catch (const std::runtime_error &ex) {
        ev.reason = ex.what();
        ev.outcome = "invalid";
      }
      return ev;
    }
    return evaluate_weight(
        *reference, a, b, x, y, truth, folds, metric, policy, &fold_options,
        checkpoints ? FoldSettings(settings) : FoldSettings{});
  };
  CvSample failures{}, review_elapsed{}, retry_elapsed{};
  CvWork failed_work{}, review_work{}, retry_work{};
  bool retrying = false;
  std::mutex costs_mutex;
  auto evaluate = [&](double a, double b, const FitOptions &settings,
                      const std::vector<Fold> &set) {
    auto start = cv_sample(cache);
    auto value = evaluate_core(a, b, settings, set);
    auto used = cv_delta(start, cv_sample(cache));
    std::lock_guard<std::mutex> lock(costs_mutex);
    if (!value.reason.empty()) {
      cv_add(failures, used);
      failed_work.add(value);
    }
    if (settings.record_logdet_samples && screen) {
      cv_add(review_elapsed, used);
      review_work.add(value);
    }
    if (retrying) {
      cv_add(retry_elapsed, used);
      retry_work.add(value);
    }
    return value;
  };
  auto retry_policy = opt.get("retry-policy", "rounds");
  require(retry_policy == "rounds" || retry_policy == "legacy",
          "invalid retry policy");
  auto retry = [&](const std::vector<Weight> &points,
                   std::vector<Evaluation> &ev) {
    retrying = true;
    retry_batch(points, ev, folds, fold_options, remaining,
                retry_policy == "legacy", evaluate);
    retrying = false;
  };
  auto geometry = opt.get("search-policy", "neighborhood");
  require(geometry == "legacy" || geometry == "grid" ||
              geometry == "neighborhood",
          "invalid search policy");
  auto coarse_begin = cv_sample(cache);
  Search result;
  if (!scorable)
    result.stop = "no scorable fold: " + folds.front().reason;
  else if (menu) {
    geometry = "menu";
    result = evaluate_menu(read_table(opt.get("weight-menu")), fold_options,
                           rule, mask || mode == "B", opt.has("strict-simplex"),
                           [&](double a, double b, const FitOptions &options) {
                             return evaluate(a, b, options, folds);
                           });
  } else
    result = search(
        opt.has("strict-simplex"), rule,
        [&](double a, double b) { return evaluate(a, b, fold_options, folds); },
        tm.weight_workers, screened ? RetryBatch{} : retry, geometry, mask,
        divisions);

  auto coarse_end = cv_sample(cache);
  CvWork coarse_work;
  for (const auto &trial : result.trials)
    coarse_work.add(trial.result);
  write_cv_cost(dir, "coarse_including_retries",
                cv_delta(coarse_begin, coarse_end), coarse_work, true);
  write_cv_cost(dir, "retry_subset", retry_elapsed, retry_work);
  auto shortlist_begin = cv_sample(cache);
  if (screen) {
    for (auto &trial : result.trials)
      for (auto &audit : trial.result.fits)
        audit.stage = "screen";
    write_screening(dir,
                    review_shortlist(result, folds, rule, *screen, evaluate));
  }
  if (screen) {
    auto total = cv_delta(shortlist_begin, cv_sample(cache));
    auto assembly = cv_delta(review_elapsed, total);
    write_cv_cost(dir, "shortlist_and_merge", assembly, {});
    write_cv_cost(dir, "review", review_elapsed, review_work);
  }
  write_cv_cost(dir, "failed_evaluation_subset", failures, failed_work, false,
                tm.weight_workers == 1);
  std::vector<const FitAudit *> audits;
  for (const auto &trial : result.trials)
    for (const auto &audit : trial.result.fits)
      audits.push_back(&audit);
  if (screen)
    write_file(dir / "cv_reuse.tsv", [&](std::ostream &out) {
      out << "context\tstage\tkey_sha256\tprefix_length\treused_"
             "prefix\tavoided_slq_matvec\tcache_reserved_bytes\n";
      for (const auto *a : audits)
        out << field(a->context) << '\t' << a->stage << '\t'
            << (a->checkpoint_key.empty() ? "NA" : a->checkpoint_key) << '\t'
            << a->probes << '\t' << a->reused_probes << '\t'
            << a->reused_slq_matvec << '\t' << checkpoint_bytes << '\n';
    });
  write_audits(dir, audits, fold_options, "cv_");
  PdTimes pd;
  double folds_s = 0;
  for (const auto &t : result.trials) {
    folds_s += t.result.fold_seconds;
    pd.add(t.result.timing);
  }
  tm.times.emplace_back("cv_fold_fit_sum", folds_s);
  tm.times.emplace_back("cv_copy_subset_sum", pd.copy);
  tm.times.emplace_back("cv_eigen_sum", pd.eigen);
  tm.times.emplace_back("cv_reconstruction_sum", pd.reconstruction);
  tm.times.emplace_back("cv_matrix_work_sum", pd.matrix_work);
  Ids columns;
  for (const auto &f : folds)
    columns.push_back("r" + std::to_string(f.repeat) + "f" +
                      std::to_string(f.fold));
  return {std::move(result),
          std::move(columns),
          metric,
          l.counts(),
          opt.has("strict-simplex") ? "simplex" : "historical",
          score_policy,
          geometry,
          retry_policy,
          rule,
          scorable,
          budget,
          std::accumulate(folds.begin(), folds.end(), size_t(0),
                          [](size_t n, const Fold &f) {
                            return n + (f.reason.empty() ? f.valid.n_elem : 0);
                          }),
          opt.get("score-col", opt.get("trait")),
          availability,
          mode,
          layers.calibration,
          screened,
          screen ? screen->probe_budget : 0};
}
// Validate complete-cohort covariance in CV score order. Candidate phenotypes
// never enter this check; the common case constructs just one full kernel.
Fusion select_fusion(const Tuning &t, const Layers &layers, const fs::path &dir,
                     double &alpha, double &beta, PdPolicy policy, Cache *cache,
                     std::optional<PopulationKernel> &selected_operator,
                     double cap, FitOptions &options) {
  const auto &result = t.search;
  const auto &trials = result.trials;
  const size_t count = trials.size();
  Ids rejected(count);
  bool partial = std::any_of(trials.begin(), trials.end(), [](const Trial &v) {
    return v.result.outcome == "uncertified";
  });
  std::vector<bool> uncertified(count, false);
  size_t selected = count, failures = 0;
  Fusion kernel;
  std::optional<FusionPlan> full;
  if (!cache && count)
    full.emplace(layers);
  auto certify_begin = cv_sample(cache);
  for (;;) {
    size_t next = count;
    for (size_t i = 0; i < count; ++i) {
      const auto &e = trials[i].result;
      if (!trials[i].selectable || !e.reason.empty() ||
          !std::isfinite(e.value) || !rejected[i].empty())
        continue;
      if (next == count || t.rule.better(e.value, trials[next].result.value))
        next = i;
    }
    if (next == count)
      break;
    const auto &v = trials[next];
    try {
      if (cache) {
        selected_operator =
            cache->prepare(layers.a.ids, v.alpha, v.beta, policy, cap);
        kernel.correction = pd_summary(selected_operator->diagnostics);
        kernel.pd_blocks = selected_operator->diagnostics;
        kernel.calibration = selected_operator->calibration;
      } else
        kernel = full->combine(v.alpha, v.beta, nullptr, policy);
    } catch (const CertificationUnavailable &ex) {
      partial = true;
      uncertified[next] = true;
      rejected[next] = ex.what();
      ++failures;
      continue;
    } catch (const std::runtime_error &ex) {
      rejected[next] = string("full coverage: ") + ex.what();
      ++failures;
      continue;
    }
    selected = next;
    if (std::isfinite(v.lambda))
      options.lambda = v.lambda;
    if (v.result.probe_limit)
      options.max_probes = v.result.probe_limit;
    if (t.screened)
      options.probes = options.max_probes;
    alpha = v.alpha;
    beta = v.beta;
    break;
  }
  CvWork certified;
  certified.points = failures + (selected < count);
  certified.complete = selected < count;
  write_cv_cost(dir, "full_kernel_certification",
                cv_delta(certify_begin, cv_sample(cache)), certified);
  write_search(dir, t, policy, cache != nullptr, kernel, options, selected,
               rejected, uncertified, failures, partial, alpha, beta);
  if (!std::isfinite(result.best))
    throw TuningFailure(count
                            ? result.stop + ": " + trials.front().result.reason
                            : result.stop);
  if (selected == count)
    throw TuningFailure(
        "no reference-eligible weights produced a valid full covariance; " +
        std::to_string(failures) + " rejected (see search.tsv)");
  return kernel;
}
} // namespace fsb
