#pragma once
#include "core.hpp"

namespace fsb {
// The returned callable owns the ordered design and the restricted operator.
// Cache-backed products retain the immutable metadata and pinned files.
// Custom operators must own their captures. Responses use training-ID order.
// No state is shared between separate weights, missingness masks or fits.
using PreparedTraitFit = std::function<Model(const vec &, FitAudit &)>;
PreparedTraitFit prepare_trait_fits(TrainKernel kernel, const mat &training,
                                    const mat &targets, FitOptions options,
                                    FitAudit &setup);
struct PopulationKernel;
struct TraitGroupAudit {
  uvec train;
  std::vector<size_t> traits;
  size_t workers, blas_threads;
  FitAudit setup;
};
struct TraitBatch {
  std::vector<Model> fits;
  std::vector<FitAudit> audits;
  std::vector<TraitGroupAudit> groups;
};
// Trait columns are independent responses. NaN denotes an unobserved row.
// Each call binds one kernel/configuration; groups share only exact masks.
TraitBatch fit_trait_groups(const PopulationKernel &, const Ids &target_ids,
                            const mat &design, const mat &traits, FitOptions,
                            size_t requested_workers = 1);
} // namespace fsb
