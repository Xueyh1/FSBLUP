#pragma once
#include "core.hpp"
#include "runlog.hpp"
#include <chrono>
#include <fstream>
#include <iostream>
#include <sys/resource.h>
#include <unistd.h>
extern "C" void openblas_set_num_threads(int);
extern "C" int openblas_get_num_threads();
extern "C" char *openblas_get_config();
namespace fsb {
struct Options {
  std::map<string, string> v;
  bool has(string k) const { return v.count(k); }
  string get(string k) const {
    require(has(k), "missing --" + k);
    return v.at(k);
  }
  string get(string k, string def) const { return has(k) ? v.at(k) : def; }
  Options(int argc, char **argv, string cmd) {
    std::set<string> allowed = {"out",      "threads",   "memory-mb",
                                "log-file", "log-level", "log-every"};
    if (cmd == "build" || cmd == "prepare")
      allowed.insert({"ped", "snp", "omics", "omics-type", "grm-method"});
    else {
      allowed.insert(
          {"A", "G", "O", "alpha", "beta", "pd-policy", "b-calibration"});
      if (cmd == "fit")
        allowed.insert({"cache",
                        "cache-backend",
                        "cache-storage",
                        "pcg-rank",
                        "design-panel",
                        "pheno",
                        "id",
                        "trait",
                        "folds",
                        "repeats",
                        "seed",
                        "folds-file",
                        "year",
                        "ngen",
                        "metric",
                        "score-col",
                        "score-prediction",
                        "omics-availability",
                        "weight-menu",
                        "write-cv-predictions",
                        "grm-method",
                        "trace-rank",
                        "slq-batch",
                        "slq-reorth",
                        "probe-solver",
                        "probes",
                        "max-probes",
                        "mode-policy",
                        "retry-policy",
                        "retry-probes",
                        "probe-seed",
                        "slq-depth",
                        "probe-batch",
                        "mc-tol",
                        "slq-tol",
                        "solver",
                        "varcomp",
                        "trace",
                        "lambda",
                        "pcg-rtol",
                        "pcg-atol",
                        "pcg-maxiter",
                        "preconditioner",
                        "max-backtracks",
                        "reml-maxiter",
                        "reml-tol",
                        "init-vu",
                        "init-ve",
                        "parallel",
                        "covar",
                        "factor",
                        "strict-simplex",
                        "score-policy",
                        "search-policy",
                        "likelihood-compare",
                        "review-policy",
                        "review-reuse",
                        "refine-reml-maxiter",
                        "refine-reml-tol",
                        "refine-slq-tol",
                        "grid-divisions",
                        "total-rhs-budget",
                        "total-matvec-budget",
                        "total-seconds",
                        "final-reml-maxiter",
                        "final-reml-tol",
                        "final-mc-tol",
                        "final-slq-tol",
                        "final-slq-depth",
                        "final-pcg-maxiter",
                        "final-pcg-rtol",
                        "final-fit-policy",
                        "final-probes",
                        "final-max-probes",
                        "final-attempts",
                        "final-max-depth",
                        "final-probe-budget",
                        "final-rhs-budget",
                        "final-matvec-budget",
                        "final-seconds",
                        "refine-probes",
                        "refine-budget",
                        "refine-top",
                        "refine-gap",
                        "refine-mc-tol",
                        "write-k"});
      else
        require(cmd == "fuse", "unknown subcommand: " + cmd);
    }
    if (cmd == "prepare")
      allowed.insert({"snp-format", "parent-cache-slots"});
    for (int i = 2; i < argc; ++i) {
      string arg = argv[i];
      require(arg.rfind("--", 0) == 0, "expected --option: " + arg);
      string key = arg.substr(2);
      require(allowed.count(key) && !has(key),
              "unknown or duplicate option: " + arg);
      if (key == "strict-simplex" || key == "write-k" ||
          key == "write-cv-predictions") {
        v[key] = "true";
        continue;
      }
      require(++i < argc && string(argv[i]).rfind("--", 0) != 0,
              "missing value for " + arg);
      v[key] = argv[i];
    }
  }
};
using Clock = std::chrono::steady_clock;
struct Timing {
  RunLog *log = nullptr;
  Clock::time_point start = Clock::now(), last = start;
  std::vector<std::pair<string, double>> times;
  size_t weight_workers = 1;
  void mark(string stage) {
    auto now = Clock::now();
    times.emplace_back(stage,
                       std::chrono::duration<double>(now - last).count());
    if (log && log->info_enabled())
      log->info("stage=" + stage +
                " seconds=" + std::to_string(times.back().second));
    last = now;
  }
  void save(const fs::path &dir) {
    write_file(dir / "timing.tsv", [&](std::ostream &f) {
      f << "stage\tseconds\n";
      for (auto &[s, t] : times)
        f << s << '\t' << t << '\n';
    });
    struct rusage usage{};
    getrusage(RUSAGE_SELF, &usage);
    write_file(dir / "runtime.tsv", [&](std::ostream &g) {
      g << "blas\tthreads\tpeak_rss_kib\twall_seconds\tweight_workers\n"
        << openblas_get_config() << '\t' << openblas_get_num_threads() << '\t'
        << usage.ru_maxrss << '\t'
        << std::chrono::duration<double>(Clock::now() - start).count() << '\t'
        << weight_workers << '\n';
    });
  }
};
struct TuningFailure : std::runtime_error {
  using std::runtime_error::runtime_error;
};
void run(const string &, const Options &, const fs::path &, double, Timing &);
} // namespace fsb
