#pragma once
#include "core.hpp"

namespace fsb {
struct Screening {
  size_t finalists, probe_budget;
  double near_gap;
  FitOptions review;
  bool competitive = false, reuse = false;
};

struct ScreeningRecord {
  double alpha, beta;
  double coarse_score;
  string coarse_status, review_status;
  size_t reserved = 0, probes = 0, rhs = 0, matvec = 0;
  double fold_seconds = 0;
  bool nearest_neighbor = false;
  double review_score = NAN;
  string coarse_reason, review_reason;
  size_t released = 0, reused = 0, saved_matvec = 0;
  double partial_difference = NAN;
  size_t common_folds = 0;
};

bool fully_scored(const Evaluation &evaluation, size_t required);
std::vector<ScreeningRecord>
review_shortlist(Search &, const std::vector<Fold> &, const ScoreRule &,
                 const Screening &, const EvaluateFolds &);

struct PairedScore {
  double competitor = NAN, difference = NAN, max_fold_difference = NAN;
  size_t folds = 0, competitor_index = 0;
  string status = "unavailable";
};
PairedScore paired_score(const Search &, size_t selected, size_t required,
                         const ScoreRule &, const Ids &full_rejections);
void write_screening(const fs::path &, const std::vector<ScreeningRecord> &);
void write_paired_scores(const fs::path &, const Search &, size_t selected,
                         const PairedScore &, const Ids &fold_names,
                         unsigned seed);
} // namespace fsb
