#pragma once
#include <armadillo>
#include <stdexcept>
#include <string>
namespace fsb {
enum class BCalibration { legacy, matched };
inline BCalibration b_calibration(const std::string &s) {
  if (s == "legacy-bb000")
    return BCalibration::legacy;
  if (s == "match-moments")
    return BCalibration::matched;
  throw std::runtime_error("unknown B calibration: " + s);
}
inline const char *calibration_name(BCalibration p) {
  return p == BCalibration::legacy ? "legacy-bb000" : "match-moments";
}
struct Calibration {
  double g_mean = NAN, g_diag = NAN, o_mean = NAN, o_diag = NAN, s = NAN,
         t = NAN, after_mean = NAN, after_diag = NAN;
};
inline arma::mat calibrated_omics(const arma::mat &g, const arma::mat &o,
                                  BCalibration method, Calibration &out) {
  out.g_mean = arma::mean(arma::mean(g));
  out.g_diag = arma::mean(g.diag());
  out.o_mean = arma::mean(arma::mean(o));
  out.o_diag = arma::mean(o.diag());
  const double scale = arma::abs(o).max(), den = out.o_mean - out.o_diag;
  const double tolerance =
      1e-14 * (method == BCalibration::legacy ? std::max(1., scale) : scale);
  if (!std::isfinite(den) || std::abs(den) <= tolerance)
    throw std::runtime_error(
        "unidentifiable BB000 omics calibration: all-element and diagonal "
        "means indistinguishable");
  out.s = (out.g_mean - out.g_diag) / den;
  out.t = method == BCalibration::legacy ? out.o_diag - out.s * out.g_diag
                                         : out.g_diag - out.s * out.o_diag;
  arma::mat result = out.s * o + out.t;
  if (!result.is_finite())
    throw std::runtime_error("nonfinite BB000 calibration");
  out.after_mean = arma::mean(arma::mean(result));
  out.after_diag = arma::mean(result.diag());
  return result;
}
} // namespace fsb
