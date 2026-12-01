#pragma once
#include <stdexcept>
namespace fsb {
// These exceptions identify recoverable failures of the variance estimator.
// Linear-system failures retain their existing, separate error path.
struct RemlIterationLimit : std::runtime_error {
  using std::runtime_error::runtime_error;
};
struct SlqDepthInsufficient : std::runtime_error {
  using std::runtime_error::runtime_error;
};
struct FinalWorkLimit : std::runtime_error {
  using std::runtime_error::runtime_error;
};
} // namespace fsb
