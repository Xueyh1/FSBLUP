#pragma once
#include "core.hpp"

namespace fsb {
struct LikelihoodDifference {
  double gain, standard_error, margin;
};

inline LikelihoodDifference
paired_likelihood(const vec &trial, const vec &baseline, double depth_error) {
  vec differences = trial - baseline;
  double se = arma::stddev(differences) / std::sqrt(double(differences.n_elem));
  return {arma::mean(differences), se,
          3.5 * se + depth_error +
              64 * arma::datum::eps * (1 + std::abs(arma::mean(trial)))};
}
} // namespace fsb
