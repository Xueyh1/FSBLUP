#pragma once
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

namespace fsb {
enum class GrmMethod { legacy, observed };
inline GrmMethod grm_method(const std::string &name) {
  if (name == "legacy-aghmatrix")
    return GrmMethod::legacy;
  if (name == "vanraden-observed")
    return GrmMethod::observed;
  throw std::runtime_error("unknown GRM method: " + name);
}
inline const char *grm_name(GrmMethod method) {
  return method == GrmMethod::legacy ? "legacy-aghmatrix" : "vanraden-observed";
}
inline bool missing_snp(double x) { return std::isnan(x) || x == -9; }
inline double centered_snp(double x, double fill, double center) {
  return (missing_snp(x) ? fill : x) - center;
}
struct SnpStats {
  bool keep = false;
  double fill = 0, p = 0, q = 0;
};
struct SnpCounts {
  std::array<size_t, 3> count{};
  size_t missing = 0;
  void add(double x) {
    if (missing_snp(x))
      ++missing;
    else if (x == 0 || x == 1 || x == 2)
      ++count[size_t(x)];
    else
      throw std::runtime_error("genotypes must be 0, 1, 2, NA or -9");
  }
  SnpStats finish(GrmMethod method) const {
    size_t observed = count[0] + count[1] + count[2], n = observed + missing;
    if (!observed || missing > n / 2)
      return {};
    double mean = (2. * count[2] + count[1]) / observed;
    if (method == GrmMethod::observed)
      return {true, mean, mean / 2, 1 - mean / 2};
    auto c = count;
    if (mean == 0 || mean == 1 || mean == 2)
      c[size_t(mean)] += missing;
    return {true, mean, (2. * c[2] + c[1]) / (2. * n),
            (2. * c[0] + c[1]) / (2. * n)};
  }
};
} // namespace fsb
