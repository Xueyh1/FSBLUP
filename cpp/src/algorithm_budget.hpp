#pragma once
#include "workflow.hpp"
#include <mutex>
namespace fsb {
// Separate from local numerical failures caught by the fold evaluator. Any
// denied reservation aborts the search and prevents partial ranking.
class AlgorithmLimit : public std::exception {
public:
  explicit AlgorithmLimit(string why) : reason(std::move(why)) {}
  const char *what() const noexcept override { return reason.c_str(); }

private:
  string reason;
};
class AlgorithmBudget {
public:
  AlgorithmBudget(size_t rhs_limit, size_t mv_limit, double wall,
                  Clock::time_point start)
      : rhs_limit_(rhs_limit), mv_limit_(mv_limit), wall_(wall), start_(start) {
  }
  void charge(size_t rhs, size_t mv);
  void save(const fs::path &, const string &stage, bool valid) const;

private:
  size_t rhs_limit_, mv_limit_, rhs_ = 0, mv_ = 0;
  double wall_;
  Clock::time_point start_;
  mutable std::mutex mutex_;
  const char *denied_ = nullptr;
};
std::shared_ptr<AlgorithmBudget> algorithm_budget(const Options &, FitOptions &,
                                                  Clock::time_point);
} // namespace fsb
