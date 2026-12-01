#pragma once
#include "cache.hpp"
#include "cli.hpp"
#include "screen.hpp"

namespace fsb {
struct Phenotype {
  Ids ids, effects, levels;
  vec y, truth;
  mat x;
  uvec ref;
};
struct Tuning {
  Search search;
  Ids fold_columns;
  string metric, coverage, domain, score_policy, search_policy, retry_policy;
  ScoreRule rule;
  size_t scorable, budget, score_records;
  string truth_column, availability, mode;
  BCalibration calibration;
  bool screened;
  size_t review_budget;
};
using FoldKey = std::pair<int, int>;
struct FoldDataPolicy {
  string metric;
  std::vector<Fold> folds;
  vec truth;
  std::map<FoldKey, Kernel> training_omics;
  double available_mib;
};
struct CVWorkspace {
  double shared_mib, per_worker_mib, worker_mib;
  size_t workers, training, panel, block;
};
Phenotype phenotype(const Options &, const Table &, double cap);
FoldDataPolicy fold_data(const Options &, const Table &, const Phenotype &,
                         const Layers &, const Ids &, const fs::path &, double,
                         Cache *, const string &);
std::optional<Screening> screening_options(const Options &, const FitOptions &,
                                           bool menu);
FitOptions fit_options(const Options &, Timing &);
PdPolicy read_policy(const Options &);
const char *policy_name(PdPolicy);
size_t feature_panel(const FitOptions &, size_t n, size_t targets,
                     size_t columns);
CVWorkspace plan_cv_workspace(const Layers &, const Layers &, size_t refs,
                              const mat &design, const std::vector<Fold> &,
                              const FitOptions &, const Cache *,
                              const string &mode, bool prospective,
                              bool simplex, double cap, int threads);
void write_cv_workspace(const fs::path &, const CVWorkspace &);
void write_audits(const fs::path &, const std::vector<const FitAudit *> &,
                  const FitOptions &, const string &);
void write_fusion_audit(const fs::path &, const Fusion &, PdPolicy,
                        BCalibration, const string &, RunLog *);
void write_kernel_impact(std::ostream &, const Fusion &, bool header);
void write_search(const fs::path &, const Tuning &, PdPolicy, bool,
                  const Fusion &, const FitOptions &, size_t, const Ids &,
                  const std::vector<bool> &, size_t, bool, double, double);
Tuning tune(const Options &, const Table &, const Phenotype &, const Layers &,
            const fs::path &, PdPolicy, double, Timing &, const FitOptions &,
            Cache *, Cache *);
Fusion select_fusion(const Tuning &, const Layers &, const fs::path &, double &,
                     double &, PdPolicy, Cache *,
                     std::optional<PopulationKernel> &, double, FitOptions &);
} // namespace fsb
