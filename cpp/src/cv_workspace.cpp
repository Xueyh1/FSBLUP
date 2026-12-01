#include "workflow.hpp"
namespace fsb {
CVWorkspace plan_cv_workspace(const Layers &layers, const Layers &l,
                              size_t refs, const mat &design,
                              const std::vector<Fold> &folds,
                              const FitOptions &opts, const Cache *cache,
                              const string &mode, bool prospective,
                              bool simplex, double cap, int threads) {
  // Dense shared layers/conditionals, design, output reserve; each private
  // task includes full reference K, nearPD/LAPACK/REML scratch and
  // BLAS/thread space.
  double n = prospective ? layers.a.ids.size() : refs;
  double shared = (8. * (layers.a.values.n_elem + layers.g.values.n_elem +
                         layers.o.values.n_elem) +
                   64. * n * n + 24. * design.n_elem) /
                      1048576. +
                  1;
  double per = (192. * n * n + 24. * n * design.n_cols) / 1048576. + 9;
  size_t ntrain = 0;
  for (const auto &fold : folds)
    ntrain = std::max(ntrain, size_t(fold.train.n_elem));
  size_t panel = feature_panel(opts, ntrain, n, design.n_cols);
  double base = 0;
  if (cache) {
    shared = (256. * layers.a.ids.size() + 32. * cache->g.columns +
              24. * design.n_elem) /
                 1048576. +
             1;
    size_t m = std::max(cache->g.columns, cache->o.columns);
    base = solver_workspace(ntrain, n, design.n_cols, opts) +
           320. * layers.a.ids.size() + 128. * n + 64. * m;
    auto min = feature_workspace(cache->g.columns, cache->o.columns, ntrain, n,
                                 panel, cache->streaming, cache->resident, 0);
    per = (base + min.minimum_bytes) / 1048576.;
  } else if (opts.trace == "hutchinson" || opts.preconditioner == "nystrom") {
    per = std::max(
        per, (64. * n * n + solver_workspace(ntrain, n, design.n_cols, opts)) /
                     1048576. +
                 9);
  }
  require(cap >= shared + per,
          "--memory-mb insufficient for one candidate workspace");
  int requested = std::min(15, threads);
  size_t workers = static_cast<size_t>(
      std::min(double(requested), std::floor((cap - shared) / per)));
  double worker_cap = (cap - shared) / workers;
  size_t block = 0;
  if (cache) {
    double condition = 0;
    if (mode == "B")
      condition = 96. * n * l.o.ids.size() +
                  128. * l.o.ids.size() * l.o.ids.size() +
                  256. * layers.a.ids.size();
    if (mode == "C")
      condition = 192. * n * n + 320. * layers.a.ids.size() +
                  128. * l.g.ids.size() * l.g.ids.size();
    if (!simplex)
      condition =
          std::max(condition, 192. * n * n + 320. * layers.a.ids.size());
    while (workers > 1 && worker_cap * 1048576. < condition + base) {
      --workers;
      worker_cap = (cap - shared) / workers;
    }
    auto plan = feature_workspace(cache->g.columns, cache->o.columns, ntrain, n,
                                  panel, cache->streaming, cache->resident,
                                  worker_cap * 1048576. - base);
    block = plan.block;
    per = (base + plan.planned_bytes) / 1048576.;
  }
  return {shared, per, worker_cap, workers, ntrain, panel, block};
}
} // namespace fsb
