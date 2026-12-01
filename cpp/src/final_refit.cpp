#include "final_refit.hpp"
#include "algorithm_budget.hpp"
#include "variance_failure.hpp"
#include <climits>
#include <ctime>
#include <fstream>
#include <limits>
#include <sys/resource.h>

namespace fsb {
namespace {
constexpr size_t unlimited = std::numeric_limits<size_t>::max();
enum class Failure { none, probe, iteration, depth, resource, numerical };
const char *failure_name(Failure f) {
  switch (f) {
  case Failure::none:
    return "none";
  case Failure::probe:
    return "probe_exhausted";
  case Failure::iteration:
    return "reml_iteration_limit";
  case Failure::depth:
    return "slq_depth";
  case Failure::resource:
    return "resource_limit";
  default:
    return "numerical_failure";
  }
}
size_t doubled(size_t value, size_t limit) {
  return value >= limit / 2 + limit % 2 ? limit : 2 * value;
}
struct Attempt {
  size_t index, prefix, maximum, depth, probes, rhs, products, cross,
      iterations;
  double init_g, init_e, g, e, ell, seconds, workspace;
  string failure, status, start;
  bool estimated;
  double cpu;
  long rss;
  long long bytes;
  double residual, projected, orthogonality, start_g, start_e, raw_residual;
};
long peak_rss() {
  struct rusage usage{};
  return getrusage(RUSAGE_SELF, &usage) == 0 ? usage.ru_maxrss : -1;
}
long long read_bytes() {
  std::ifstream io("/proc/self/io");
  string key;
  long long value;
  while (io >> key >> value)
    if (key == "read_bytes:")
      return value;
  return -1;
}
struct Meter {
  const FinalFitConfig &config;
  Clock::time_point began = Clock::now();
  size_t rhs = 0, products = 0, probes = 0;
  double seconds() const {
    return std::chrono::duration<double>(Clock::now() - began).count();
  }
  void check(size_t n, size_t k) const {
    if (seconds() >= config.seconds_cap)
      throw FinalWorkLimit("final wall-time budget exhausted");
    if (n > config.rhs_cap - rhs)
      throw FinalWorkLimit("final RHS budget exhausted");
    if (k > config.matvec_cap - products)
      throw FinalWorkLimit("final matvec budget exhausted");
  }
};
void write_ledger(const fs::path &dir, const FinalFitConfig &config,
                  const CvCost &cv, double alpha, double beta,
                  const FitOptions &o, const Meter &meter,
                  const std::vector<Attempt> &rows, bool ok) {
  write_file(dir / "final_attempts.tsv", [&](std::ostream &out) {
    out << "attempt\talpha\tbeta\tseed\tinitial_probes\tmax_probes\tslq_"
           "depth\tstart\trequested_Vu\trequested_Ve\tVu\tVe\tcontrast_"
           "loglik\tupdates\tprobes_used\tRHS\tmatvec_including_cross\tcross_"
           "RHS\tseconds\tworkspace_mib\tfailure_kind\tstatus\tvariance_"
           "estimated\tcpu_s\tprocess_peak_rss_kib\tOS_read_bytes\tactual_"
           "start_Vu\tactual_start_Ve\tmax_checked_true_residual_over_"
           "tol\tprojected_residual_over_tol\torthogonality_over_tol\treml_"
           "maxiter\tpcg_maxiter\treml_tol\tmc_tol\tslq_tol\tpcg_rtol\tpcg_"
           "atol\tmax_checked_true_residual_norm\n";
    for (const auto &a : rows)
      out << a.index << '\t' << alpha << '\t' << beta << '\t' << o.seed << '\t'
          << a.prefix << '\t' << a.maximum << '\t' << a.depth << '\t' << a.start
          << '\t' << a.init_g << '\t' << a.init_e << '\t' << a.g << '\t' << a.e
          << '\t' << a.ell << '\t' << a.iterations << '\t' << a.probes << '\t'
          << a.rhs << '\t' << a.products << '\t' << a.cross << '\t' << a.seconds
          << '\t' << a.workspace << '\t' << a.failure << '\t' << field(a.status)
          << '\t' << a.estimated << '\t' << a.cpu << '\t' << a.rss << '\t'
          << a.bytes << '\t' << a.start_g << '\t' << a.start_e << '\t'
          << a.residual << '\t' << a.projected << '\t' << a.orthogonality
          << '\t' << o.max_reml << '\t' << o.max_pcg << '\t' << o.score_tol
          << '\t' << o.mc_tol << '\t' << o.slq_tol << '\t' << o.rtol << '\t'
          << o.atol << '\t' << a.raw_residual << '\n';
  });
  write_file(dir / "deployment.tsv", [&](std::ostream &out) {
    auto cap = [](size_t n) {
      return n == unlimited ? string("unlimited") : std::to_string(n);
    };
    out << "policy\tfull_kernel_certified\tfinal_converged\tprediction_"
           "validated\tattempts\tCV_screen_probes\tCV_review_probes\tCV_"
           "RHS\tCV_matvec_including_cross\tfinal_probe_budget\tfinal_RHS_"
           "budget\tfinal_matvec_budget\tfinal_time_budget_s\tfinal_memory_"
           "mib\tfinal_probes\tfinal_RHS\tfinal_matvec_including_cross\tfinal_"
           "wall_s\ttotal_probes\ttotal_RHS\ttotal_matvec_including_cross\tCV_"
           "visited\tCV_selectable_scores\tCV_review_budget\n"
        << (config.retry ? "retry" : "strict") << "\t1\t"
        << rows.back().estimated << '\t' << ok << '\t' << rows.size() << '\t'
        << cv.coarse_probes << '\t' << cv.review_probes << '\t' << cv.rhs
        << '\t' << cv.matvec + cv.cross_rhs << '\t' << cap(config.probe_cap)
        << '\t' << cap(config.rhs_cap) << '\t' << cap(config.matvec_cap) << '\t'
        << config.seconds_cap << '\t' << o.memory_mb << '\t' << meter.probes
        << '\t' << meter.rhs << '\t' << meter.products << '\t'
        << meter.seconds() << '\t'
        << cv.coarse_probes + cv.review_probes + meter.probes << '\t'
        << cv.rhs + meter.rhs << '\t'
        << cv.matvec + cv.cross_rhs + meter.products << '\t' << cv.visited
        << '\t' << cv.selectable << '\t' << cv.review_budget << '\n';
  });
}
} // namespace
void AlgorithmBudget::charge(size_t rhs, size_t mv) {
  std::lock_guard<std::mutex> lock(mutex_);
  if (!denied_) {
    if (std::chrono::duration<double>(Clock::now() - start_).count() >= wall_)
      denied_ = "total algorithm time budget exhausted";
    else if (rhs > rhs_limit_ - rhs_)
      denied_ = "total algorithm RHS budget exhausted";
    else if (mv > mv_limit_ - mv_)
      denied_ = "total algorithm matvec budget exhausted";
  }
  if (denied_)
    throw AlgorithmLimit(denied_);
  rhs_ += rhs;
  mv_ += mv;
}
void AlgorithmBudget::save(const fs::path &dir, const string &stage,
                           bool valid) const {
  std::lock_guard<std::mutex> lock(mutex_);
  write_file(dir / "algorithm_budget.tsv", [&](std::ostream &out) {
    out << "stage\tprediction_validated\tRHS\tmatvec_including_cross\twall_"
           "s\tRHS_limit\tmatvec_limit\tseconds_limit\tstatus\n"
        << stage << '\t' << valid << '\t' << rhs_ << '\t' << mv_ << '\t'
        << std::chrono::duration<double>(Clock::now() - start_).count() << '\t'
        << (rhs_limit_ == unlimited ? "unlimited" : std::to_string(rhs_limit_))
        << '\t'
        << (mv_limit_ == unlimited ? "unlimited" : std::to_string(mv_limit_))
        << '\t' << wall_ << '\t'
        << (denied_ ? denied_
            : valid ? "completed"
                    : "fit_failed")
        << '\n';
  });
}
std::shared_ptr<AlgorithmBudget>
algorithm_budget(const Options &opt, FitOptions &fit, Clock::time_point start) {
  if (!opt.has("total-rhs-budget") && !opt.has("total-matvec-budget") &&
      !opt.has("total-seconds"))
    return {};
  require(fit.trace == "hutchinson",
          "total solver budgets require stochastic REML");
  double seconds = opt.has("total-seconds")
                       ? number(opt.get("total-seconds"))
                       : std::numeric_limits<double>::infinity();
  require(seconds > 0, "positive --total-seconds required");
  auto make_limit = [&](const char *key) {
    return opt.has(key) ? size_t(integer(opt.get(key), 0)) : unlimited;
  };
  auto quota = std::make_shared<AlgorithmBudget>(
      make_limit("total-rhs-budget"), make_limit("total-matvec-budget"),
      seconds, start);
  fit.charge = [quota](size_t rhs, size_t mv) { quota->charge(rhs, mv); };
  return quota;
}
CvCost cv_cost(const Tuning &t) {
  CvCost c;
  c.visited = t.search.trials.size();
  c.review_budget = t.review_budget;
  for (const auto &trial : t.search.trials)
    if (trial.selectable && fully_scored(trial.result, t.scorable))
      ++c.selectable;
  for (const auto &trial : t.search.trials)
    for (const auto &f : trial.result.fits) {
      (f.stage == "review" ? c.review_probes : c.coarse_probes) += f.probes;
      c.rhs += f.rhs;
      c.matvec += f.matvec;
      c.cross_rhs += f.cross_rhs;
    }
  return c;
}
FinalFitConfig final_fit_config(const Options &opt, const FitOptions &o) {
  FinalFitConfig f;
  auto policy = opt.get("final-fit-policy", "strict");
  require(policy == "strict" || policy == "retry",
          "unknown --final-fit-policy");
  f.retry = policy == "retry";
  auto positive = [&](const char *key) {
    if (!opt.has(key))
      return 0.;
    auto v = number(opt.get(key));
    require(v > 0, string("--") + key + " must be positive");
    return v;
  };
  if (opt.has("final-reml-maxiter"))
    f.reml_max = integer(opt.get("final-reml-maxiter"), 0);
  if (opt.has("final-pcg-maxiter"))
    f.pcg_max = integer(opt.get("final-pcg-maxiter"), 1);
  if (opt.has("final-slq-depth"))
    f.depth = integer(opt.get("final-slq-depth"), 2);
  f.reml_tol = positive("final-reml-tol");
  f.mc_tol = positive("final-mc-tol");
  f.slq_tol = positive("final-slq-tol");
  f.pcg_tol = positive("final-pcg-rtol");
  require(o.trace == "hutchinson" || (!f.depth && !f.mc_tol && !f.slq_tol),
          "final stochastic precision requires Hutchinson");
  require((o.varcomp == "ai-reml" || o.varcomp == "em-reml") ||
              (!f.reml_tol && f.reml_max < 0),
          "final REML settings require AI/EM");
  require(o.solver == "pcg" || (!f.pcg_tol && f.pcg_max < 0),
          "final PCG settings require PCG");

  f.prefix = integer(opt.get("final-probes", "0"), 0);
  f.max_probes = integer(opt.get("final-max-probes", "0"), 0);
  f.max_depth = integer(opt.get("final-max-depth", "0"), 0);
  f.attempts = integer(opt.get("final-attempts", f.retry ? "3" : "1"), 1);
  auto cap = [&](const char *key, size_t def) {
    return opt.has(key) ? size_t(integer(opt.get(key), 0)) : def;
  };
  f.rhs_cap = cap("final-rhs-budget", f.retry ? 1000000 : unlimited);
  f.matvec_cap = cap("final-matvec-budget", f.retry ? 10000000 : unlimited);
  f.probe_cap = cap("final-probe-budget", unlimited);
  f.seconds_cap = opt.has("final-seconds") ? number(opt.get("final-seconds"))
                  : f.retry ? 86400.
                            : std::numeric_limits<double>::infinity();
  f.limited = f.retry || f.rhs_cap != unlimited || f.matvec_cap != unlimited ||
              f.probe_cap != unlimited || opt.has("final-seconds");
  require(f.seconds_cap > 0, "positive --final-seconds required");
  require(f.retry || f.attempts == 1, "multiple attempts require retry policy");
  for (auto key : {"final-probes", "final-max-probes", "final-max-depth"})
    if (opt.has(key))
      require(integer(opt.get(key), 2) >= 2,
              "invalid final probe or depth setting");
  require((!f.limited && !f.prefix && !f.max_probes && !f.max_depth) ||
              o.trace == "hutchinson",
          "final solve budgets and retries require stochastic REML");
  return f;
}
Model run_final_fit(const fs::path &dir, FitOptions &terminal,
                    const FinalFitConfig &config, const CvCost &cv,
                    double alpha, double beta, const FinalFit &fit,
                    FitAudit &audit) {
  const FitOptions original = terminal;
  Meter meter{config};
  std::vector<Attempt> attempts;
  FitOptions opt = original;
  if (config.reml_max >= 0)
    opt.max_reml = config.reml_max;
  if (config.pcg_max >= 0)
    opt.max_pcg = config.pcg_max;
  if (config.depth)
    opt.slq_depth = config.depth;
  if (config.reml_tol)
    opt.score_tol = config.reml_tol;
  if (config.mc_tol)
    opt.mc_tol = config.mc_tol;
  if (config.slq_tol)
    opt.slq_tol = config.slq_tol;
  if (config.pcg_tol)
    opt.rtol = config.pcg_tol;
  if (config.prefix)
    opt.probes = config.prefix;
  const size_t max =
      config.max_probes ? config.max_probes
      : config.retry ? std::max(opt.max_probes,
                                doubled(doubled(opt.probes, INT_MAX), INT_MAX))
                     : std::max(opt.max_probes, opt.probes);
  require(opt.probes <= max, "final probe prefix exceeds final maximum");
  const size_t depth = config.max_depth ? config.max_depth : opt.slq_depth;
  require(depth >= opt.slq_depth, "final depth ceiling below initial depth");
  opt.max_probes =
      config.retry ? std::clamp(original.max_probes, opt.probes, max) : max;
  const bool metered = config.limited || bool(original.charge);
  if (metered)
    opt.charge = [&](size_t n, size_t k) {
      meter.check(n, k);
      if (original.charge)
        original.charge(n, k);
      meter.rhs += n;
      meter.products += k;
    };
  string context = audit.context, start = "configured";
  for (size_t attempt = 1;; ++attempt) {
    size_t before_rhs = meter.rhs, before_mv = meter.products;
    double before_s = meter.seconds();
    auto cpu = std::clock();
    auto bytes = read_bytes();
    Model result;
    Failure failure = Failure::none;
    bool algorithm_stopped = false;
    audit = {};
    audit.context = context;
    opt.max_probes = std::min(opt.max_probes, config.probe_cap - meter.probes);
    try {
      if (opt.max_probes < opt.probes)
        throw FinalWorkLimit("final probe budget exhausted");
      if (metered)
        opt.charge(0, 0);
      if (opt.event)
        opt.event(context + " deployment_attempt=" + std::to_string(attempt) +
                  " prefix=" + std::to_string(opt.probes) +
                  " max_probes=" + std::to_string(opt.max_probes) +
                  " depth=" + std::to_string(opt.slq_depth));
      result = fit(opt, audit);
      if (metered)
        opt.charge(0, 0);
      require(result.u.is_finite() && result.yhat.is_finite(),
              "nonfinite final prediction");
    } catch (const AlgorithmLimit &ex) {
      failure = Failure::resource;
      algorithm_stopped = true;
      audit.status = ex.what();
    } catch (const FinalWorkLimit &ex) {
      failure = Failure::resource;
      audit.status = ex.what();
    } catch (const ProbeExhausted &ex) {
      failure = Failure::probe;
      audit.status = ex.what();
    } catch (const RemlIterationLimit &ex) {
      failure = Failure::iteration;
      audit.status = ex.what();
    } catch (const SlqDepthInsufficient &ex) {
      failure = Failure::depth;
      audit.status = ex.what();
    } catch (const std::runtime_error &ex) {
      failure = Failure::numerical;
      audit.status = ex.what();
    }
    if (!metered) {
      meter.rhs += audit.rhs;
      meter.products += audit.matvec + audit.cross_rhs;
    }
    meter.probes += audit.probes;
    bool ok = failure == Failure::none;
    attempts.push_back(
        {attempt,
         opt.probes,
         opt.max_probes,
         opt.slq_depth,
         audit.probes,
         meter.rhs - before_rhs,
         meter.products - before_mv,
         audit.cross_rhs,
         audit.updates,
         opt.initial_g,
         opt.initial_e,
         ok ? result.vu : audit.last_vu,
         ok ? result.ve : audit.last_ve,
         ok ? audit.final_lik : audit.last_lik,
         meter.seconds() - before_s,
         audit.workspace_mib,
         failure_name(failure),
         audit.status,
         start,
         ok || audit.estimated,
         double(std::clock() - cpu) / CLOCKS_PER_SEC,
         peak_rss(),
         bytes < 0 ? -1 : read_bytes() - bytes,
         audit.worst_true_ratio,
         audit.verified_projection ? audit.projected_residual : NAN,
         audit.verified_projection ? audit.orthogonality : NAN,
         audit.initial_vu,
         audit.initial_ve,
         audit.worst_true_norm});
    if (config.retry)
      write_audits(dir, {&audit}, opt,
                   "attempt_" + std::to_string(attempt) + "_");
    write_ledger(dir, config, cv, alpha, beta, opt, meter, attempts, ok);
    terminal = opt;
    terminal.charge = original.charge;
    if (algorithm_stopped)
      throw AlgorithmLimit(audit.status);
    if (ok)
      return result;
    if (!config.retry || attempt >= config.attempts ||
        failure == Failure::resource || failure == Failure::numerical)
      throw std::runtime_error(audit.status);
    size_t next = doubled(std::max(opt.probes, audit.probes), max);
    size_t new_depth = failure == Failure::depth ? doubled(opt.slq_depth, depth)
                                                 : opt.slq_depth;
    bool warm = failure == Failure::iteration &&
                (attempt > 1 || next == opt.probes) &&
                start != "rescaled_initial_variances" && audit.initial_vu > 0 &&
                audit.initial_ve > 0;
    if (next == opt.probes && new_depth == opt.slq_depth && !warm)
      throw std::runtime_error(audit.status);
    opt.probes = next;
    opt.max_probes =
        std::min(max, std::max(opt.max_probes, doubled(next, max)));
    opt.slq_depth = new_depth;
    if (warm) {
      opt.initial_g = .75 * audit.initial_vu;
      opt.initial_e = 1.25 * audit.initial_ve;
      start = "rescaled_initial_variances";
    }
  }
}
} // namespace fsb
