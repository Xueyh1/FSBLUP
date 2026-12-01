#include "screen.hpp"
#include <ostream>
namespace fsb {
bool fully_scored(const Evaluation &evaluation, size_t required) {
  return required && evaluation.reason.empty() &&
         std::isfinite(evaluation.value) &&
         std::count_if(evaluation.scores.begin(), evaluation.scores.end(),
                       [](double v) { return std::isfinite(v); }) == required;
}

namespace {
// Start with the known bottleneck. Unscored and successful folds follow
// in their original canonical order. Scores always go back to their own slot.
Evaluation competitive_review(const Trial &trial,
                              const std::vector<Fold> &folds,
                              const Screening &plan,
                              const EvaluateFolds &evaluate, size_t &remaining,
                              ScreeningRecord &record) {
  std::vector<size_t> order;
  for (size_t i = 0; i < folds.size(); ++i)
    if (folds[i].reason.empty())
      order.push_back(i);
  auto priority = [&](size_t i) {
    auto &state = trial.result.fold_state;
    int status = i < state.size() ? state[i] : 0;
    return status == 1 ? 0 : status == 0 ? 1 : 2;
  };
  std::stable_sort(order.begin(), order.end(), [&](size_t i, size_t j) {
    return priority(i) < priority(j);
  });
  Evaluation all;
  all.scores.assign(folds.size(), NAN);
  all.fold_state.resize(folds.size());
  all.final_fit_indices.assign(folds.size(), size_t(-1));
  const size_t prefix = plan.review.max_probes;
  size_t offset = 0;
  while (offset < order.size()) {
    size_t width = std::min(order.size() - offset, remaining / prefix);
    if (!width) {
      all.reason = "review budget insufficient for remaining folds";
      all.outcome = "budget_unreviewed";
      break;
    }
    std::vector<Fold> chunk;
    chunk.reserve(width);
    for (size_t j = 0; j < width; ++j)
      chunk.push_back(folds[order[offset + j]]);
    size_t reserve = width * prefix;
    auto fine = evaluate(trial.alpha, trial.beta, plan.review, chunk);
    size_t consumed = 0;
    for (const auto &fit : fine.fits)
      consumed += fit.probes;
    require(consumed <= reserve, "review prefix exceeds reserved fold budget");
    remaining -= consumed;
    record.reserved += reserve;
    record.released += reserve - consumed;
    for (size_t j = 0; j < width; ++j) {
      auto index = order[offset + j];
      if (j < fine.scores.size())
        all.scores[index] = fine.scores[j];
      if (j < fine.fold_state.size())
        all.fold_state[index] = fine.fold_state[j];
      if (j < fine.final_fit_indices.size() &&
          fine.final_fit_indices[j] != size_t(-1))
        all.final_fit_indices[index] =
            all.fits.size() + fine.final_fit_indices[j];
    }
    all.fits.insert(all.fits.end(), std::make_move_iterator(fine.fits.begin()),
                    std::make_move_iterator(fine.fits.end()));
    all.fold_attempts += fine.fold_attempts;
    all.successful_fold_fits += fine.successful_fold_fits;
    all.fold_seconds += fine.fold_seconds;
    all.timing.add(fine.timing);
    all.nearpd_blocks += fine.nearpd_blocks;
    all.max_relative_norm_f =
        std::max(all.max_relative_norm_f, fine.max_relative_norm_f);
    all.correction = std::move(fine.correction);
    if (!fine.reason.empty()) {
      all.reason = std::move(fine.reason);
      all.outcome = std::move(fine.outcome);
      all.probe_exhausted = fine.probe_exhausted;
      break;
    }
    offset += width;
  }
  if (all.reason.empty()) {
    long double sum = 0;
    for (double score : all.scores)
      if (std::isfinite(score))
        sum += score;
    all.value = double(sum / order.size());
  }
  return all;
}
} // namespace

std::vector<ScreeningRecord> review_shortlist(Search &search,
                                              const std::vector<Fold> &folds,
                                              const ScoreRule &rule,
                                              const Screening &plan,
                                              const EvaluateFolds &evaluate) {
  const size_t required =
      std::count_if(folds.begin(), folds.end(),
                    [](const Fold &f) { return f.reason.empty(); });
  if (!required)
    return {};
  std::vector<size_t> complete, exhausted;
  std::vector<ScreeningRecord> records;
  for (size_t i = 0; i < search.trials.size(); ++i) {
    auto &trial = search.trials[i];
    auto &result = trial.result;
    records.push_back({trial.alpha, trial.beta, result.value, result.outcome,
                       "screened_out"});
    records.back().coarse_reason = result.reason;
    if (fully_scored(result, required))
      complete.push_back(i);
    else if (result.probe_exhausted)
      exhausted.push_back(i);
    else
      records.back().review_status = "ineligible";
    trial.selectable = false;
  }
  // A tolerance comparison is not a strict weak ordering. Rank by taking
  // successive winners in the original order using the same rule as search.
  std::vector<size_t> ranked;
  while (!complete.empty()) {
    auto best = complete.begin();
    for (auto it = std::next(best); it != complete.end(); ++it)
      if (rule.better(records[*it].coarse_score, records[*best].coarse_score))
        best = it;
    ranked.push_back(*best);
    complete.erase(best);
  }
  std::vector<size_t> shortlist;
  if (!ranked.empty()) {
    const auto &winner = records[ranked.front()];
    auto distance = [&](size_t i) {
      return std::max(std::abs(records[i].alpha - winner.alpha),
                      std::abs(records[i].beta - winner.beta));
    };
    double ring = INFINITY;
    for (size_t i = 0; i < records.size(); ++i) {
      double radius = distance(i);
      if (radius > 0)
        ring = std::min(ring, radius);
    }
    for (size_t i = 0; i < records.size(); ++i)
      records[i].nearest_neighbor = distance(i) == ring;
    for (size_t j = 0; j < ranked.size(); ++j) {
      size_t i = ranked[j];
      if (j < plan.finalists || records[i].nearest_neighbor ||
          std::abs(static_cast<long double>(records[i].coarse_score) -
                   winner.coarse_score) <=
              static_cast<long double>(plan.near_gap) * rule.scale)
        shortlist.push_back(i);
    }
    std::stable_partition(exhausted.begin(), exhausted.end(), [&](size_t i) {
      return records[i].nearest_neighbor;
    });
  }
  if (plan.competitive) {
    // One-sided descriptive loss gaps on *shared completed folds*, then
    // completion coverage, proximity and visit order. An absent score is
    // unknown. Never infer validation loss from a log-det standard error.
    for (auto i : exhausted) {
      long double sum = 0;
      auto &r = records[i];
      for (size_t j = 0; j < search.trials[i].result.scores.size(); ++j) {
        double value = search.trials[i].result.scores[j];
        if (!std::isfinite(value))
          continue;
        ++r.common_folds;
        if (!ranked.empty()) {
          double leader = search.trials[ranked.front()].result.scores[j];
          sum += rule.minimize ? value - leader : leader - value;
        }
      }
      if (r.common_folds && !ranked.empty())
        r.partial_difference = double(sum / r.common_folds);
    }
    std::stable_sort(exhausted.begin(), exhausted.end(),
                     [&](size_t i, size_t j) {
                       const auto &a = records[i], &b = records[j];
                       if (std::isfinite(a.partial_difference) !=
                           std::isfinite(b.partial_difference))
                         return std::isfinite(a.partial_difference);
                       if (a.common_folds != b.common_folds)
                         return a.common_folds > b.common_folds;
                       if (a.partial_difference < b.partial_difference)
                         return true;
                       if (b.partial_difference < a.partial_difference)
                         return false;
                       return a.nearest_neighbor && !b.nearest_neighbor;
                     });
    auto insert = shortlist.begin() + std::min<size_t>(2, shortlist.size());
    for (auto i : exhausted)
      if (records[i].partial_difference <= plan.near_gap * rule.scale)
        insert = shortlist.insert(insert, i) + 1;
    for (auto i : exhausted)
      if (!(records[i].partial_difference <= plan.near_gap * rule.scale))
        shortlist.push_back(i);
  } else if (!exhausted.empty()) {
    shortlist.insert(shortlist.begin() + std::min<size_t>(2, shortlist.size()),
                     exhausted.front());
    shortlist.insert(shortlist.end(), std::next(exhausted.begin()),
                     exhausted.end());
  }
  size_t remaining = plan.probe_budget;
  search.best = NAN;
  for (auto i : shortlist) {
    auto &record = records[i];
    if (plan.review.max_probes >
        remaining / (plan.competitive ? 1 : required)) {
      record.review_status = "budget_unreviewed";
      continue;
    }

    auto &trial = search.trials[i];
    auto &coarse = trial.result;
    Evaluation fine;
    if (plan.competitive)
      fine =
          competitive_review(trial, folds, plan, evaluate, remaining, record);
    else {
      record.reserved = required * plan.review.max_probes;
      remaining -= record.reserved;
      fine = evaluate(trial.alpha, trial.beta, plan.review, folds);
    }

    record.review_status =
        fully_scored(fine, required) ? "reviewed" : fine.outcome;
    for (const auto &fit : fine.fits) {
      record.probes += fit.probes;
      record.reused += fit.reused_probes;
      record.saved_matvec += fit.reused_slq_matvec;
      record.rhs += fit.rhs;
      record.matvec += fit.matvec;
    }
    require(record.probes <= record.reserved,
            "refinement probe budget exceeded");
    record.fold_seconds = fine.fold_seconds;
    record.review_reason = fine.reason;
    record.review_score = fine.value;
    trial.selectable = record.review_status == "reviewed";
    trial.reviewed = true;
    fine.probe_limit = plan.review.max_probes;
    fine.discarded_probes = coarse.discarded_probes;
    for (auto &fit : coarse.fits) {
      fine.discarded_probes += fit.probes;
      fit.stage = "screen";
    }
    for (auto &fit : fine.fits)
      fit.stage = "review";
    for (auto &index : fine.final_fit_indices)
      if (index != size_t(-1))
        index += coarse.fits.size();
    coarse.fits.insert(coarse.fits.end(),
                       std::make_move_iterator(fine.fits.begin()),
                       std::make_move_iterator(fine.fits.end()));
    fine.fits = std::move(coarse.fits);
    fine.fold_attempts += coarse.fold_attempts;
    fine.successful_fold_fits += coarse.successful_fold_fits;
    fine.fold_seconds += coarse.fold_seconds;
    fine.timing.add(coarse.timing);
    coarse = std::move(fine);
  }
  // Preserve deterministic original visit order even when review order differs.
  for (const auto &trial : search.trials)
    if (trial.selectable && (!std::isfinite(search.best) ||
                             rule.better(trial.result.value, search.best))) {
      search.best = trial.result.value;
      search.alpha = trial.alpha;
      search.beta = trial.beta;
    }
  search.stop += std::isfinite(search.best)
                     ? " | shortlisted review"
                     : " | no candidate completed high-precision review";
  return records;
}

PairedScore paired_score(const Search &search, size_t selected, size_t required,
                         const ScoreRule &rule, const Ids &full_rejections) {
  PairedScore pair;
  pair.competitor_index = search.trials.size();
  require(full_rejections.size() == search.trials.size(),
          "full-cohort rejection ledger mismatch");
  if (selected >= search.trials.size())
    return pair;
  for (size_t i = 0; i < search.trials.size(); ++i) {
    const auto &trial = search.trials[i];
    if (i != selected && full_rejections[i].empty() && trial.selectable &&
        fully_scored(trial.result, required) &&
        (!std::isfinite(pair.competitor) ||
         rule.better(trial.result.value, pair.competitor))) {
      pair.competitor = trial.result.value;
      pair.competitor_index = i;
    }
  }
  if (!std::isfinite(pair.competitor))
    return pair;
  const auto &a = search.trials[selected].result.scores;
  const auto &b = search.trials[pair.competitor_index].result.scores;
  require(a.size() == b.size(), "comparison fold mismatch");
  long double sum = 0;
  pair.max_fold_difference = 0;
  for (size_t j = 0; j < a.size(); ++j) {
    if (!std::isfinite(a[j]) || !std::isfinite(b[j]))
      continue;
    const long double delta = rule.minimize
                                  ? static_cast<long double>(b[j]) - a[j]
                                  : static_cast<long double>(a[j]) - b[j];
    sum += delta;
    ++pair.folds;
    pair.max_fold_difference =
        std::max(pair.max_fold_difference, double(std::abs(delta)));
  }
  require(pair.folds == required, "comparison missing common scoring folds");
  pair.difference = sum / pair.folds;
  pair.status =
      rule.better(search.trials[selected].result.value, pair.competitor)
          ? "observed_preference"
          : "tied_or_full_cohort_fallback";
  return pair;
}

void write_screening(const fs::path &dir,
                     const std::vector<ScreeningRecord> &records) {
  write_file(dir / "screening.tsv", [&](std::ostream &f) {
    f << "alpha\tbeta\tcoarse_score\tcoarse_status\treview_status\treserved_"
         "probes\tactual_probes\trhs\tmatvec\tfold_seconds\tnearest_visited_"
         "neighbor\treview_score\tcoarse_reason\treview_reason\treturned_"
         "probes\treused_prefix\treused_slq_matvec\tcoarse_common_"
         "folds\tpartial_loss_gap\n";
    for (const auto &r : records)
      f << r.alpha << '\t' << r.beta << '\t' << r.coarse_score << '\t'
        << r.coarse_status << '\t' << r.review_status << '\t' << r.reserved
        << '\t' << r.probes << '\t' << r.rhs << '\t' << r.matvec << '\t'
        << r.fold_seconds << '\t' << r.nearest_neighbor << '\t'
        << r.review_score << '\t' << field(r.coarse_reason) << '\t'
        << field(r.review_reason) << '\t' << r.released << '\t' << r.reused
        << '\t' << r.saved_matvec << '\t' << r.common_folds << '\t'
        << r.partial_difference << '\n';
  });
}

void write_paired_scores(const fs::path &dir, const Search &search,
                         size_t selected, const PairedScore &pair,
                         const Ids &fold_names, unsigned seed) {
  const auto &left = search.trials[selected],
             &right = search.trials[pair.competitor_index];
  auto fit_for = [](const Trial &trial, size_t j) -> const FitAudit * {
    if (j >= trial.result.final_fit_indices.size())
      return nullptr;
    const size_t index = trial.result.final_fit_indices[j];
    return index < trial.result.fits.size() ? &trial.result.fits[index]
                                            : nullptr;
  };
  write_file(dir / "paired_cv.tsv", [&](std::ostream &out) {
    out << "fold\tselected_alpha\tselected_beta\tcompetitor_alpha\tcompetitor_"
           "beta\tselected_score\tcompetitor_score\tcompetitor_minus_"
           "selected\tprobe_seed\tselected_probes\tcompetitor_probes\tselected_"
           "logdet_se\tcompetitor_logdet_se\tshared_prefix\tpaired_logdet_"
           "se\tselected_rhs\tcompetitor_rhs\tselected_matvec\tcompetitor_"
           "matvec\tselected_slq_depth_delta_per_n\tcompetitor_slq_depth_delta_"
           "per_n\tselected_menu_lambda\tcompetitor_menu_lambda\tuncertainty_"
           "status\n";
    for (size_t j = 0; j < fold_names.size(); ++j) {
      double a = left.result.scores[j], b = right.result.scores[j];
      if (!std::isfinite(a) || !std::isfinite(b))
        continue;
      out << fold_names[j] << '\t' << left.alpha << '\t' << left.beta << '\t'
          << right.alpha << '\t' << right.beta << '\t' << a << '\t' << b << '\t'
          << b - a << '\t' << seed;
      auto l = fit_for(left, j), r = fit_for(right, j);
      if (!l || !r) {
        out << "\tNA\tNA\tNA\tNA\t0\tNA\tNA\tNA\tNA\tNA\tNA\tNA" << '\t'
            << left.lambda << '\t' << right.lambda << "\tunavailable\n";
        continue;
      }
      size_t common =
          std::min(l->logdet_samples.n_elem, r->logdet_samples.n_elem);
      double se = NAN;
      if (common >= 2) {
        vec diff =
            r->logdet_samples.head(common) - l->logdet_samples.head(common);
        se = arma::stddev(diff) / std::sqrt(double(common));
      }
      out << '\t' << l->probes << '\t' << r->probes << '\t' << l->logdet_se
          << '\t' << r->logdet_se << '\t' << common << '\t' << se << '\t'
          << l->rhs << '\t' << r->rhs << '\t' << l->matvec << '\t' << r->matvec
          << '\t' << l->depth_error << '\t' << r->depth_error << '\t'
          << left.lambda << '\t' << right.lambda << '\t'
          << (std::isfinite(se) ? "conditional_paired_logdet"
                                : "no_shared_probe_samples")
          << '\n';
    }
  });
}
} // namespace fsb
