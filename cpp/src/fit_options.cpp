#include "workflow.hpp"
namespace fsb {
FitOptions fit_options(const Options &opt, Timing &tm) {
  FitOptions o;
  o.memory_mb = number(opt.get("memory-mb", "8192"));
  o.solver = opt.get("solver", "pcg");
  o.varcomp = opt.get("varcomp", "ai-reml");
  o.trace = opt.get("trace", "exact");
  require(o.solver == "pcg" || o.solver == "direct", "unknown solver");
  require(o.varcomp == "ai-reml" || o.varcomp == "em-reml" ||
              o.varcomp == "profile-reml" || o.varcomp == "fixed",
          "unknown varcomp");
  require(o.trace == "exact" || o.trace == "hutchinson",
          "trace backend unavailable: " + o.trace);
  require(!opt.has("trace") || o.varcomp == "ai-reml" || o.varcomp == "em-reml",
          "--trace applies to AI/EM");
  require((o.varcomp == "fixed") ==
              (opt.has("lambda") || opt.has("weight-menu")),
          "--varcomp fixed requires --lambda or a --weight-menu; other "
          "estimators estimate lambda");
  if (opt.has("lambda")) {
    o.lambda = number(opt.get("lambda"));
    require(o.lambda >= 0, "lambda must be nonnegative");
  }
  o.rtol = number(opt.get("pcg-rtol", "1e-11"));
  o.atol = number(opt.get("pcg-atol", "1e-13"));
  require(o.rtol > 0 && o.atol >= 0, "invalid PCG tolerances");
  auto panel = opt.get("design-panel", "1");
  o.design_panel = panel == "auto" ? 0 : integer(panel, 1);
  o.streamed_design = opt.get("cache-storage", "auto") == "stream";
  require(!opt.has("design-panel") || o.solver == "pcg",
          "--design-panel requires PCG");
  o.max_pcg = integer(opt.get("pcg-maxiter", "2000"), 1);
  o.max_reml = integer(
      opt.get("reml-maxiter", o.varcomp == "em-reml" ? "20000" : "200"), 1);
  o.score_tol = number(opt.get("reml-tol", "1e-8"));
  require(o.score_tol > 0, "invalid score tolerance");
  o.preconditioner = opt.get("preconditioner", "jacobi");
  require(o.preconditioner == "jacobi" || o.preconditioner == "identity" ||
              o.preconditioner == "nystrom",
          "unknown preconditioner");
  o.rank = integer(opt.get("pcg-rank", "16"), 1);
  require(!opt.has("pcg-rank") || o.preconditioner == "nystrom",
          "--pcg-rank requires nystrom");
  if (o.solver == "direct")
    for (auto key : {"pcg-rtol", "pcg-atol", "pcg-maxiter", "preconditioner"})
      require(!opt.has(key), string("--") + key + " requires PCG");
  if (o.varcomp == "fixed" || o.varcomp == "profile-reml")
    for (auto key : {"reml-maxiter", "reml-tol", "init-vu", "init-ve"})
      require(!opt.has(key), string("--") + key + " requires AI/EM");
  require(opt.has("init-vu") == opt.has("init-ve"),
          "supply both initial variances");
  if (opt.has("init-vu")) {
    o.initial_g = number(opt.get("init-vu"));
    o.initial_e = number(opt.get("init-ve"));
    require(o.initial_g > 0 && o.initial_e > 0,
            "positive initial variances required");
  }
  auto mode_policy = opt.get("mode-policy", "compare");
  require(mode_policy == "compare" || mode_policy == "local",
          "unknown mode policy");
  require(!opt.has("mode-policy") || o.trace == "hutchinson",
          "--mode-policy requires stochastic REML");
  o.compare_interiors = mode_policy == "compare";
  if (o.trace == "hutchinson") {
    require(o.solver == "pcg", "Hutchinson requires PCG");
    string backend = opt.get("probe-solver", "pcg");
    require(backend == "pcg" || backend == "lanczos", "unknown probe solver");
    o.probe_lanczos = backend == "lanczos";
    auto compare = opt.get("likelihood-compare", "checked");
    require(compare == "checked" || (compare == "screened" && o.probe_lanczos),
            "--likelihood-compare requires checked, or screened with "
            "--probe-solver lanczos");
    o.likelihood_screen = compare == "screened";
    o.trace_rank = integer(opt.get("trace-rank", "0"), 0);
    auto orth = opt.get("slq-reorth", "full");
    require(orth == "full" || orth == "local",
            "invalid SLQ reorthogonalization");
    o.full_reorth = orth == "full";
    o.probes = integer(opt.get("probes", "16"), 2);
    o.max_probes = integer(opt.get("max-probes", "256"), o.probes);
    o.seed = integer(opt.get("probe-seed", "42"), 0);
    o.slq_depth = integer(opt.get("slq-depth", "12"), 2);
    o.batch = integer(opt.get("probe-batch", "8"), 1);
    o.slq_batch = integer(opt.get("slq-batch", "1"), 1);
    require(
        o.slq_batch <= o.batch && (!o.full_reorth || o.slq_batch == 1),
        "--slq-batch must fit probe batch; panels require --slq-reorth local");
    o.mc_tol = number(opt.get("mc-tol", ".025"));
    o.slq_tol = number(opt.get("slq-tol", "1e-5"));
    require(o.mc_tol > 0 && o.slq_tol > 0, "invalid stochastic tolerances");
  } else
    for (auto key : {"slq-batch", "trace-rank", "slq-reorth", "probe-solver",
                     "probes", "max-probes", "probe-seed", "slq-depth",
                     "probe-batch", "mc-tol", "slq-tol", "likelihood-compare"})
      require(!opt.has(key), string("--") + key + " requires hutchinson");
  if (opt.has("max-backtracks"))
    require(o.varcomp == "ai-reml" || o.trace == "hutchinson",
            "--max-backtracks requires AI or stochastic updating");
  o.max_backtracks = integer(
      opt.get("max-backtracks", o.trace == "hutchinson" ? "39" : "54"), 0);
  o.log_every = integer(opt.get("log-every", "10"), 1);
  o.record_every = o.log_every;
  if (tm.log) {
    o.trace_rhs = tm.log->trace_enabled();
    if (tm.log->info_enabled())
      tm.log->info("solver=" + o.solver + " varcomp=" + o.varcomp +
                   " trace=" + o.trace);
    if (tm.log->debug_enabled())
      o.event = [log = tm.log](const string &s) {
        if (log->trace_enabled())
          log->trace(s);
        else
          log->debug(s);
      };
  }
  return o;
}
size_t feature_panel(const FitOptions &o, size_t n, size_t targets, size_t p) {
  size_t width = 1;
  if (o.trace == "hutchinson")
    width = std::max(o.batch, size_t(o.trace_rank));
  else if (o.varcomp != "fixed" || o.solver == "direct")
    width = 32;
  if (o.preconditioner == "nystrom")
    width = std::max(width, size_t(o.rank));
  return std::min(std::max(width, design_panel_width(n, targets, p, o)), n);
}
PdPolicy read_policy(const Options &opt) {
  auto value = opt.get("pd-policy", "strict");
  if (value == "strict")
    return PdPolicy::strict;
  if (value == "nearPD" || value == "nearpd")
    return PdPolicy::near_pd;
  throw std::runtime_error("unknown --pd-policy: " + value +
                           " (expected strict or nearPD)");
}
std::optional<Screening> screening_options(const Options &opt,
                                           const FitOptions &opts, bool menu) {
  require(opt.has("refine-probes") ||
              (!opt.has("review-reuse") && !opt.has("review-policy") &&
               !opt.has("refine-reml-maxiter") && !opt.has("refine-reml-tol") &&
               !opt.has("refine-slq-tol")),
          "--review-policy and --review-reuse require staged search");
  std::optional<Screening> screen;
  if (opt.has("refine-probes")) {
    require(
        !menu && opts.trace == "hutchinson" && !opt.has("retry-probes"),
        "shortlist review requires stochastic search without --retry-probes");
    FitOptions review = opts;
    review.probes = review.max_probes = integer(opt.get("refine-probes"), 2);
    require(review.probes > opts.probes,
            "--refine-probes must exceed --probes");
    review.mc_tol = number(opt.get("refine-mc-tol", opt.get("mc-tol", ".025")));
    require(review.mc_tol > 0 && review.mc_tol <= opts.mc_tol,
            "--refine-mc-tol must be positive and at most --mc-tol");
    review.max_reml =
        opt.has("refine-reml-maxiter")
            ? integer(opt.get("refine-reml-maxiter"), opts.max_reml)
            : opts.max_reml;
    review.score_tol = opt.has("refine-reml-tol")
                           ? number(opt.get("refine-reml-tol"))
                           : opts.score_tol;
    review.slq_tol = opt.has("refine-slq-tol")
                         ? number(opt.get("refine-slq-tol"))
                         : opts.slq_tol;
    require(review.score_tol > 0 && review.score_tol <= opts.score_tol &&
                review.slq_tol > 0 && review.slq_tol <= opts.slq_tol,
            "refine REML and SLQ tolerances must be positive and at most their "
            "coarse values");
    review.record_logdet_samples = true;
    // The shortlist is serial. Retain the same evaluator and memory cap.
    double gap = number(opt.get("refine-gap", "0.01"));
    require(gap >= 0, "--refine-gap must be nonnegative");
    auto policy = opt.get("review-policy", "legacy");
    require(policy == "legacy" || policy == "competitive",
            "invalid --review-policy");
    auto reuse =
        opt.get("review-reuse", policy == "competitive" ? "prefix" : "off");
    require(reuse == "prefix" || reuse == "off", "invalid --review-reuse");
    screen = Screening{size_t(integer(opt.get("refine-top", "3"), 1)),
                       size_t(integer(opt.get("refine-budget"), 1)),
                       gap,
                       review,
                       policy == "competitive",
                       reuse == "prefix"};
  }
  return screen;
}
} // namespace fsb
