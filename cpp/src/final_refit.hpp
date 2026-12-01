#pragma once
#include "workflow.hpp"
namespace fsb {
struct CvCost {
  size_t visited = 0, selectable = 0, review_budget = 0;
  size_t coarse_probes = 0, review_probes = 0, rhs = 0, matvec = 0,
         cross_rhs = 0;
};
struct FinalFitConfig {
  bool retry = false, limited = false;
  size_t prefix = 0, max_probes = 0, max_depth = 0, attempts = 1;
  int reml_max = -1, pcg_max = -1, depth = 0;
  double reml_tol = 0, mc_tol = 0, slq_tol = 0, pcg_tol = 0;
  size_t rhs_cap, matvec_cap, probe_cap;
  double seconds_cap = 0;
};
FinalFitConfig final_fit_config(const Options &, const FitOptions &);
CvCost cv_cost(const Tuning &);
using FinalFit = std::function<Model(const FitOptions &, FitAudit &)>;
Model run_final_fit(const fs::path &, FitOptions &, const FinalFitConfig &,
                    const CvCost &, double, double, const FinalFit &,
                    FitAudit &);
} // namespace fsb
