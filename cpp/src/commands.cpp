#include "algorithm_budget.hpp"
#include "cache.hpp"
#include "cli.hpp"
#include "final_refit.hpp"
#include "workflow.hpp"
#include <numeric>
namespace fsb {
namespace {
void save_ids(const fs::path &p, const Ids &ids) {
  write_file(p, [&](std::ostream &f) {
    f << "id\n";
    for (auto &id : ids)
      f << field(id) << '\n';
  });
}
Kernel raw_features(const fs::path &p, bool snp, bool fpkm, double cap,
                    Features &qc, Timing &tm,
                    GrmMethod method = GrmMethod::legacy) {
  auto features = read_features(p, cap);
  tm.mark(snp ? "read_snp" : "read_omics");
  qc = snp ? genomic(std::move(features.values), method)
           : omics(std::move(features.values), fpkm);
  return {std::move(features.ids), std::move(qc.k)};
}
void build(const Options &opt, const fs::path &dir, double cap, Timing &tm) {
  auto p = read_table(opt.get("ped"));
  for (auto &s : p.header)
    for (char &c : s)
      c = std::tolower(static_cast<unsigned char>(c));
  unique_ids(p.header);
  auto a = pedigree(p.column("id"), p.column("sire"), p.column("dam"), cap);
  tm.mark("pedigree");
  Features gq, oq;
  auto type = opt.get("omics-type", "generic");
  require(type == "generic" || type == "fpkm", "unknown omics type");
  auto g = raw_features(opt.get("snp"), true, false, cap, gq, tm,
                        grm_method(opt.get("grm-method", "legacy-aghmatrix")));
  write_file(dir / "grm.tsv", [&](auto &f) {
    f << "method\tretained\tfiltered\timputed\n"
      << opt.get("grm-method", "legacy-aghmatrix") << '\t' << gq.kept << '\t'
      << gq.filtered << '\t' << gq.imputed << '\n';
  });
  tm.mark("genomic");
  tm.times.emplace_back("G_preprocess",
                        tm.times.back().second - gq.gram_seconds);
  tm.times.emplace_back("G_gram", gq.gram_seconds);
  auto o = raw_features(opt.get("omics"), false, type == "fpkm", cap, oq, tm);
  tm.mark("omics");
  tm.times.emplace_back("O_preprocess",
                        tm.times.back().second - oq.gram_seconds);
  tm.times.emplace_back("O_gram", oq.gram_seconds);
  write_file(dir / "memory.tsv", [&](std::ostream &f) {
    f << "estimated_dense_mib\tlimit_mib\n"
      << std::max(
             {budget(a.ids.size(), 0, cap),
              budget(g.ids.size(), gq.kept + gq.filtered, cap),
              budget(o.ids.size(), oq.kept + oq.filtered + oq.constant, cap)})
      << '\t' << cap << '\n';
  });
  write_file(dir / "qc.tsv", [&](std::ostream &q) {
    q << "layer\tsamples\tretained_features\tfiltered_features\tconstant_"
         "removed\timputed_cells\n";
    q << "A\t" << a.ids.size() << "\tNA\tNA\tNA\tNA\n";
    for (auto item :
         {std::make_tuple("G", &g, &gq), std::make_tuple("O", &o, &oq)}) {
      auto [name, k, v] = item;
      q << name << '\t' << k->ids.size() << '\t' << v->kept << '\t'
        << v->filtered << '\t' << v->constant << '\t' << v->imputed << '\n';
    }
  });
  for (auto item : {std::make_pair("A", &a), std::make_pair("G", &g),
                    std::make_pair("O", &o)}) {
    auto [name, k] = item;
    write_matrix(dir / (string(name) + ".tsv"), k->ids, k->values);
    save_ids(dir / (string(name) + ".ids.tsv"), k->ids);
  }
  Layers layers{std::move(a), std::move(g), std::move(o)};
  string mode;
  try {
    mode = layers.mode();
  } catch (const std::runtime_error &) {
    mode = "unsupported";
  }
  write_file(dir / "coverage.tsv", [&](std::ostream &f) {
    f << "mode\tcounts\n" << mode << '\t' << layers.counts() << '\n';
  });
  tm.mark("write");
}
} // namespace
void run(const string &cmd, const Options &opt, const fs::path &dir, double cap,
         Timing &tm) {
  if (cmd == "prepare") {
    auto type = opt.get("omics-type", "generic");
    require(type == "generic" || type == "fpkm", "unknown omics type");
    auto format = opt.get("snp-format", "f64");
    require(format == "f64" || format == "2bit", "invalid --snp-format");
    prepare_cache(opt.get("ped"), opt.get("snp"), opt.get("omics"),
                  type == "fpkm", dir, cap, format == "2bit",
                  grm_method(opt.get("grm-method", "legacy-aghmatrix")),
                  size_t(integer(opt.get("parent-cache-slots", "8192"), 0)));
    tm.mark("prepare");
    return;
  }
  if (cmd == "build") {
    build(opt, dir, cap, tm);
    return;
  }
  require(!opt.has("grm-method") || opt.has("cache"),
          "--grm-method on fit requires cache provenance");
  const auto policy = read_policy(opt);
  const auto calibration =
      b_calibration(opt.get("b-calibration", "legacy-bb000"));
  require(opt.has("cache") ||
              (!opt.has("cache-storage") && !opt.has("cache-backend")),
          "cache options require --cache");
  double output_estimate = 0, output_available = 0;
  auto check_write_space = [&](const Ids &ids) {
    if (cmd != "fuse" && !opt.has("write-k"))
      return;
    double need = 52. * ids.size() * ids.size() + 4096;
    for (auto &id : ids)
      need += 8 * (id.size() + 4);
    auto available = fs::space(dir).available;
    require(available > need, "insufficient staging disk space for --write-k");
    output_estimate = need;
    output_available = available;
  };
  Layers l;
  std::optional<Cache> cache;
  bool use_op = false;
  if (opt.has("cache")) {
    require(!opt.has("A") && !opt.has("G") && !opt.has("O"),
            "--cache conflicts with external kernels");
    cache.emplace(opt.get("cache"), cap);
    if (opt.has("grm-method"))
      require(cache->g.method == grm_method(opt.get("grm-method")),
              "requested GRM method differs from cache");
    auto storage = opt.get("cache-storage", "auto");
    require(storage == "auto" || storage == "stream" || storage == "resident",
            "invalid cache storage");
    cache->streaming = storage == "stream";
    cache->resident = storage == "resident";
    check_write_space(cache->ped.ids);
    auto mode = cache->mode();
    require(!cache->resident || mode == "A",
            "resident storage requires common coverage");
    double a = number(opt.get("alpha", "0")), b = number(opt.get("beta", "0"));
    auto backend = opt.get("cache-backend", "auto");
    require(backend == "auto" || backend == "operator" || backend == "dense",
            "invalid cache backend");
    bool compatible =
        !opt.has("write-k") && opt.get("varcomp", "ai-reml") != "profile-reml";
    double full_need = (160. * cache->ped.ids.size() * cache->ped.ids.size() +
                        64. * cache->ped.ids.size() *
                            std::max(cache->g.columns, cache->o.columns)) /
                       1048576.;
    use_op = compatible && backend != "dense" &&
             (mode == "A" || full_need > cap || backend == "operator");
    if (backend == "auto" && !opt.has("alpha") && !opt.has("strict-simplex") &&
        full_need <= cap)
      use_op = false;
    require(backend != "operator" || use_op,
            "operator backend cannot materialize --write-k, profile-reml or "
            "uncertified weights; use dense backend");
    if (use_op)
      l = {{cache->ped.ids, {}}, {cache->g.ids, {}}, {cache->o.ids, {}}};
    else {
      double need = (160. * cache->ped.ids.size() * cache->ped.ids.size() +
                     64. * cache->ped.ids.size() *
                         std::max(cache->g.columns, cache->o.columns)) /
                    1048576.;
      require(need <= cap, "mode " + mode +
                               " requires full dense covariance "
                               "certification/materialization; estimated MiB=" +
                               std::to_string(need) +
                               "; increase --memory-mb or use common-coverage "
                               "simplex PCG without --write-k");
      l = cache->materialize(cap);
    }
  } else
    l = {read_kernel(opt.get("A"), cap), read_kernel(opt.get("G"), cap),
         read_kernel(opt.get("O"), cap)};
  if (!cache)
    check_write_space(l.a.ids);
  l.calibration = calibration;
  if (cache)
    cache->calibration = calibration;
  auto mode = l.mode();
  write_file(dir / "memory.tsv", [&](std::ostream &f) {
    f << "estimated_dense_mib\tlimit_mib\n"
      << (use_op ? (256. * cache->ped.ids.size() +
                    64. * std::max(cache->g.columns, cache->o.columns)) /
                       1048576.
                 : budget(l.a.ids.size(), 0, cap))
      << '\t' << cap << '\n';
  });
  write_file(dir / "coverage.tsv", [&](std::ostream &f) {
    f << "mode\tcounts\n" << mode << '\t' << l.counts() << '\n';
  });
  tm.mark("read_kernels");
  bool fixed = opt.has("alpha");
  require(!fixed ||
              (!opt.has("weight-menu") && !opt.has("omics-availability") &&
               !opt.has("write-cv-predictions")),
          "validation options require automatic weights");
  require(opt.has("refine-probes") == opt.has("refine-budget") &&
              (!fixed || !opt.has("refine-probes")) &&
              (opt.has("refine-probes") ||
               (!opt.has("refine-top") && !opt.has("refine-gap") &&
                !opt.has("refine-mc-tol"))),
          "review options require --refine-probes and --refine-budget during "
          "weight search");
  require(fixed == opt.has("beta"), "supply both alpha and beta");
  double a = 0, b = 0;
  if (fixed) {
    a = number(opt.get("alpha"));
    b = number(opt.get("beta"));
    if (opt.has("strict-simplex"))
      require(a >= 0 && b >= 0 && a + b <= 1, "weights outside simplex");
  }
  Fusion k;
  std::optional<PopulationKernel> selected_operator;
  Phenotype p;
  FitOptions opts;
  size_t scored_records = 0;
  FinalFitConfig deployment;
  CvCost cv;
  std::shared_ptr<AlgorithmBudget> algorithm;
  auto save_usage = [&] {
    if (cache)
      write_file(dir / "cache_usage.tsv", [&](auto &f) {
        f << "mode\tbackend\tfeature_bytes\tread_calls\tread_seconds\tdecode_"
             "seconds\tverified_cache_bytes\tstorage\ttargets\tactive_"
             "component_ids\tcalibration_bytes\ttraining_preload_"
             "bytes\ttraining_bytes\tcross_bytes\trequested_"
             "backend\tcertification_backend\tfallback_reason\tcertification_"
             "mib\tplanned_panel\trequested_rhs\tactual_panel\tpanel_workspace_"
             "bytes\trhs_split_calls\trhs_split_reason\tmax_coefficient_"
             "bytes\tgrm_method\tactive_ancestors\tpedigree_requested_"
             "rhs\tpedigree_panel\tpedigree_temp_bytes\tpedigree_split_"
             "calls\tpedigree_seconds\tpedigree_rhs\n"
          << mode << '\t' << (use_op ? "operator" : "dense") << '\t'
          << cache->io.bytes.load() << '\t' << cache->io.reads.load() << '\t'
          << cache->io.read_ns.load() * 1e-9 << '\t'
          << cache->io.decode_ns.load() * 1e-9 << '\t' << cache->verified_bytes
          << '\t'
          << (cache->streaming  ? "stream"
              : cache->resident ? "resident"
                                : "auto")
          << '\t' << p.ids.size() << '\t'
          << (selected_operator ? selected_operator->active_count : 0);
        for (const auto &bytes : cache->io.phase_bytes)
          f << '\t' << bytes.load();
        f << '\t' << opt.get("cache-backend", "auto") << '\t'
          << (selected_operator ? selected_operator->certification
                                : (use_op ? "operator" : "dense"))
          << '\t'
          << (selected_operator ? selected_operator->fallback_reason : "")
          << '\t'
          << (selected_operator ? selected_operator->certification_mib : 0)
          << '\t' << cache->io.planned_panel.load() << '\t'
          << cache->io.requested_rhs.load() << '\t'
          << cache->io.actual_panel.load() << '\t'
          << cache->io.peak_temporary_bytes.load() << '\t'
          << cache->io.split_calls.load() << '\t'
          << (cache->io.split_calls.load() ? "workspace budget" : "none")
          << '\t' << cache->io.coefficient_bytes.load() << '\t'
          << grm_name(cache->g.method) << '\t' << cache->io.ped_ancestors.load()
          << '\t' << cache->io.ped_request.load() << '\t'
          << cache->io.ped_width.load() << '\t' << cache->io.ped_bytes.load()
          << '\t' << cache->io.ped_splits.load() << '\t'
          << cache->io.pedigree_ns.load() * 1e-9 << '\t'
          << cache->io.pedigree_rhs.load();
        f << '\n';
      });
  };
  if (cmd == "fit") {
    opts = fit_options(opt, tm);
    deployment = final_fit_config(opt, opts);
    algorithm = algorithm_budget(opt, opts, tm.start);
    auto target = opt.get("score-prediction", "u");
    require(target == "u" || target == "yhat", "invalid --score-prediction");
    opts.score_yhat = target == "yhat";
    require(!opt.has("retry-policy") || (!fixed && opts.trace == "hutchinson"),
            "--retry-policy requires stochastic automatic tuning");
    require(!opt.has("search-policy") || !fixed,
            "--search-policy requires automatic tuning");
    require(!opt.has("retry-probes") || (!fixed && opts.trace == "hutchinson"),
            "--retry-probes requires stochastic automatic tuning");
    require(!opt.has("score-policy") || !fixed,
            "--score-policy requires automatic tuning");
    int random = opt.has("folds") || opt.has("repeats") || opt.has("seed");
    require(random + opt.has("folds-file") + opt.has("year") + opt.has("ngen") +
                    fixed <=
                1,
            "fixed weights, random folds, external folds and time split are "
            "mutually exclusive");
    auto t = read_table(opt.get("pheno"));
    p = phenotype(opt, t, cap);
    opts.ids = &p.ids;
    positions(l.a.ids, p.ids);
    tm.mark("read_phenotype");
    if (!fixed) {
      try {
        const auto tuning =
            tune(opt, t, p, l, dir, policy, cap, tm, opts,
                 use_op ? &*cache : nullptr, cache ? &*cache : nullptr);
        scored_records = tuning.score_records;
        cv = cv_cost(tuning);
        if (tuning.screened && opt.has("refine-mc-tol"))
          opts.mc_tol = number(opt.get("refine-mc-tol"));
        tm.mark("search");
        k = select_fusion(tuning, l, dir, a, b, policy,
                          use_op ? &*cache : nullptr, selected_operator, cap,
                          opts);
      } catch (const AlgorithmLimit &ex) {
        algorithm->save(dir, "cv", false);
        save_usage();
        throw TuningFailure(ex.what());
      } catch (const TuningFailure &) {
        if (algorithm)
          algorithm->save(dir, "cv", false);
        save_usage();
        throw;
      }
    }
  } else
    require(fixed, "fuse requires alpha and beta");
  if (fixed && use_op) {
    selected_operator = cache->prepare(l.a.ids, a, b, policy, cap);
    k.correction = pd_summary(selected_operator->diagnostics);
    k.pd_blocks = selected_operator->diagnostics;
    k.calibration = selected_operator->calibration;
  } else if (fixed)
    k = fuse(l, a, b, nullptr, policy);
  tm.mark("fusion");
  PdTimes pd;
  for (const auto &b : k.pd_blocks)
    pd.add(b.timing);
  tm.times.emplace_back("nearPD_copy_subset", pd.copy);
  tm.times.emplace_back("nearPD_eigen", pd.eigen);
  tm.times.emplace_back("nearPD_reconstruction", pd.reconstruction);
  tm.times.emplace_back("nearPD_matrix_work", pd.matrix_work);
  write_file(dir / "fusion.tsv", [&](std::ostream &f) {
    f << "mode\talpha\tbeta\tcorrection\tpd_policy\tscope\n"
      << mode << '\t' << a << '\t' << b << '\t' << k.correction << '\t'
      << policy_name(policy) << "\tfull\n";
  });
  write_fusion_audit(dir, k, policy, calibration, mode, tm.log);
  if (tm.log)
    tm.log->info("scope=full pd=" + k.correction);
  if (cmd == "fuse" || opt.has("write-k")) {
    require(fs::space(dir).available > 52. * l.a.ids.size() * l.a.ids.size(),
            "insufficient disk space for --write-k");
    write_matrix(dir / "K_raw.tsv", l.a.ids, k.raw);
    write_matrix(dir / "K.tsv", l.a.ids, k.k);
    save_ids(dir / "ids.tsv", l.a.ids);
    write_file(dir / "matrix_output_budget.tsv", [&](auto &f) {
      f << "estimated_bytes\tavailable_bytes\n"
        << output_estimate << '\t' << output_available << '\n';
    });
    tm.mark("write_kernels");
  }
  if (cmd == "fit") {
    auto idx = positions(l.a.ids, p.ids);
    FitAudit audit;
    audit.context =
        "final alpha=" + std::to_string(a) + " beta=" + std::to_string(b);
    Model m;
    try {
      auto fit = [&](const FitOptions &opts, FitAudit &audit) -> Model {
        if (opts.trace == "hutchinson") {
          double need =
              (160. * l.a.ids.size() +
               p.ref.n_elem * (8. * (2. * opts.slq_depth + 12 * p.x.n_cols) +
                               80. * opts.batch) +
               opts.max_probes * (opts.slq_depth * 96. + 64.)) /
                  1048576. +
              9;
          require(need < cap,
                  "stochastic solver workspace exceeds --memory-mb");
        }

        if (use_op) {
          auto op = selected_operator->restrict(
              p.ids, p.ref, cap,
              solver_workspace(p.ref.n_elem, p.ids.size(), p.x.n_cols, opts) /
                  1048576.,
              feature_panel(opts, p.ref.n_elem, p.ids.size(), p.x.n_cols));
          return fit_operator(op, p.x.rows(p.ref), p.x, p.y.elem(p.ref), opts,
                              audit);
        } else
          return fit_dense(k.k, idx, p.x, p.y, p.ref, opts, audit);
      };
      m = run_final_fit(dir, opts, deployment, cv, a, b, fit, audit);
      if (algorithm)
        algorithm->save(dir, "final", true);
    } catch (const OutputFailure &) {
      throw;
    } catch (const AlgorithmLimit &ex) {
      algorithm->save(dir, "final", false);
      save_usage();
      write_audits(dir, {&audit}, opts, "");
      throw TuningFailure(ex.what());
    } catch (const std::runtime_error &error) {
      if (algorithm)
        algorithm->save(dir, "final", false);
      if (fixed && !algorithm && !deployment.limited && audit.steps.empty() &&
          audit.rhs == 0)
        throw;
      save_usage();
      audit.status = error.what();
      write_audits(dir, {&audit}, opts, "");
      throw TuningFailure("final fit failed: " + audit.status);
    }
    save_usage();
    tm.mark("final_reml_blup");
    if (tm.log && tm.log->info_enabled())
      tm.log->info("stage=model alpha=" + std::to_string(a) +
                   " beta=" + std::to_string(b) +
                   " n_train=" + std::to_string(p.ref.n_elem) +
                   " status=" + m.status + " RHS=" + std::to_string(audit.rhs));
    write_file(dir / "predictions.tsv", [&](std::ostream &f) {
      f << "id\trole\tu\tyhat\n";
      for (size_t i = 0; i < p.ids.size(); ++i)
        f << field(p.ids[i]) << '\t'
          << (std::isfinite(p.y[i]) ? "reference" : "candidate") << '\t'
          << m.u[i] << '\t' << m.yhat[i] << '\n';
    });
    write_audits(dir, {&audit}, opts, "");
    write_file(dir / "model.tsv", [&](std::ostream &g) {
      g << "Vu\tVe\tlambda\tstatus\tprofile_"
           "objective\treference\tcandidate\tsolver\tvarcomp\ttrace\tcontrast_"
           "loglik\tscore_prediction\tscore_col\tscored_records_per_point";
      write_kernel_impact(g, k, true);
      g << '\n'
        << m.vu << '\t' << m.ve << '\t' << m.lambda << '\t' << m.status << '\t';
      if (std::isfinite(m.objective))
        g << m.objective;
      else
        g << "NA";
      g << '\t' << p.ref.n_elem << '\t' << p.ids.size() - p.ref.n_elem << '\t'
        << opts.solver << '\t' << opts.varcomp << '\t'
        << ((opts.varcomp == "fixed" || opts.varcomp == "profile-reml")
                ? "none"
                : opts.trace)
        << '\t' << audit.final_lik << '\t' << (opts.score_yhat ? "yhat" : "u")
        << '\t' << field(opt.get("score-col", opt.get("trait"))) << '\t'
        << scored_records;
      write_kernel_impact(g, k, false);
      g << '\n';
    });
    write_file(dir / "fixed.tsv", [&](std::ostream &h) {
      h << "term\testimate\n";
      for (size_t i = 0; i < p.effects.size(); ++i)
        h << field(p.effects[i]) << '\t' << m.b[i] << '\n';
    });
    write_file(dir / "reference_levels.tsv", [&](std::ostream &levels) {
      levels << "factor_reference\n";
      for (auto &v : p.levels)
        levels << field(v) << '\n';
    });
  }
  tm.mark("write");
}
} // namespace fsb
