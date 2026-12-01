#pragma once
#include "core.hpp"

namespace fsb {
// The returned callable owns the ordered design and the restricted operator.
// As with TrainKernel itself, backing cache files and their Cache object must
// remain alive and immutable. It accepts only responses in training-ID order.
// No state is shared between separate weights, missingness masks or fits.
using PreparedTraitFit = std::function<Model(const vec &, FitAudit &)>;
PreparedTraitFit prepare_trait_fits(TrainKernel kernel, const mat &training,
                                    const mat &targets, FitOptions options,
                                    FitAudit &setup);
} // namespace fsb
