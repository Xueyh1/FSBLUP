#pragma once
#include "core.hpp"
#include <mutex>
#include <optional>

namespace fsb {
// Shift-independent spectral measures of unscaled K, never an estimate of
// V, a PCG solution, or a convergence decision.
struct LanczosRule {
  vec nodes, weights;
  double first() const { return arma::dot(weights, nodes); }
  double logdet(double g, double e) const {
    return arma::dot(weights, arma::log(g * nodes + e));
  }
};
using RulePair = std::pair<LanczosRule, LanczosRule>;
struct ProbeCheckpoint {
  string fingerprint;
  std::vector<RulePair> rules;
  std::optional<RulePair> design, response;
  size_t slq_matvec = 0;
};

class ReviewCache {
public:
  ReviewCache(const Layers &, const Ids &, const mat &design,
              const vec &response, const vec &truth, const std::vector<Fold> &,
              const std::map<std::pair<int, int>, Kernel> &masked,
              const fs::path &manifest, const string &availability, PdPolicy,
              const FitOptions &coarse, const FitOptions &fine);
  // Capacity is charged to the search even when some weights are unvisited.
  static double maximum_bytes(size_t candidates, size_t folds,
                              const FitOptions &coarse);
  std::shared_ptr<ProbeCheckpoint> slot(double alpha, double beta,
                                        const Fold &);

private:
  std::map<std::pair<int, int>, string> folds_;
  std::map<std::tuple<double, double, string>, std::shared_ptr<ProbeCheckpoint>>
      entries_;
  std::mutex mutex_;
};
} // namespace fsb
