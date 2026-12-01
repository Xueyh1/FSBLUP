#pragma once
#include "cache.hpp"
#include <chrono>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <sys/resource.h>

namespace fsb {
struct CvSample {
  double wall = 0, cpu = 0;
  uint64_t feature = 0, preload = 0, training = 0, cross = 0, physical = 0,
           verified = 0;
  long rss = 0;
};
inline CvSample cv_sample(const Cache *cache) {
  CvSample s;
  s.wall = std::chrono::duration<double>(
               std::chrono::steady_clock::now().time_since_epoch())
               .count();
  timespec ts{};
  clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts);
  s.cpu = static_cast<double>(ts.tv_sec) + 1e-9 * ts.tv_nsec;
  rusage u{};
  getrusage(RUSAGE_SELF, &u);
  s.rss = u.ru_maxrss;
  if (cache) {
    s.feature = cache->io.bytes.load();
    s.preload = cache->io.phase_bytes[1].load();
    s.training = cache->io.phase_bytes[2].load();
    s.cross = cache->io.phase_bytes[3].load();
    s.verified = cache->verified_bytes;
  }
  std::ifstream io("/proc/self/io");
  string field;
  uint64_t value = 0;
  while (io >> field >> value)
    if (field == "read_bytes:") {
      s.physical = value;
      break;
    }
  return s;
}
inline CvSample cv_delta(const CvSample &a, const CvSample &b) {
  return {
      b.wall - a.wall,         b.cpu - a.cpu,           b.feature - a.feature,
      b.preload - a.preload,   b.training - a.training, b.cross - a.cross,
      b.physical - a.physical, b.verified - a.verified, b.rss};
}
inline void cv_add(CvSample &a, const CvSample &b) {
  a.wall += b.wall;
  a.cpu += b.cpu;
  a.feature += b.feature;
  a.preload += b.preload;
  a.training += b.training;
  a.cross += b.cross;
  a.physical += b.physical;
  a.verified += b.verified;
  a.rss = std::max(a.rss, b.rss);
}
struct CvWork {
  size_t points = 0, complete = 0, folds = 0, rhs = 0, matvec = 0, probes = 0,
         reused = 0, saved = 0;
  void add(const Evaluation &e) {
    ++points;
    complete += std::isfinite(e.value) && e.reason.empty();
    folds += e.fold_attempts;
    for (const auto &f : e.fits) {
      rhs += f.rhs;
      matvec += f.matvec;
      probes += f.probes;
      reused += f.reused_probes;
      saved += f.reused_slq_matvec;
    }
  }
};
inline void write_cv_cost(const fs::path &dir, const string &phase,
                          const CvSample &s, const CvWork &w,
                          bool first = false, bool attributable = true) {
  std::ofstream f(dir / "cv_stage_cost.tsv",
                  first ? std::ios::trunc : std::ios::app);
  require(bool(f), "cannot open CV cost ledger");
  if (first)
    f << "phase\twall_s\tprocess_cpu_s\tprocess_peak_rss_kib\tlogical_feature_"
         "bytes\ttrain_preload_bytes\ttraining_bytes\tcross_bytes\tphysical_"
         "read_bytes\tverified_bytes\tpoints\tcomplete\tfold_"
         "attempts\trhs\tmatvec\tlogical_probes\treused_prefix\tavoided_slq_"
         "matvec\n";
  f << std::setprecision(17) << phase << '\t' << s.wall;
  if (attributable)
    f << '\t' << s.cpu << '\t' << s.rss << '\t' << s.feature << '\t'
      << s.preload << '\t' << s.training << '\t' << s.cross << '\t'
      << s.physical << '\t' << s.verified;
  else
    f << "\tNA\t" << s.rss << "\tNA\tNA\tNA\tNA\tNA\tNA";
  f << '\t' << w.points << '\t' << w.complete << '\t' << w.folds << '\t'
    << w.rhs << '\t' << w.matvec << '\t' << w.probes << '\t' << w.reused << '\t'
    << w.saved << '\n';
  f.close();
  require(bool(f), "incomplete CV cost ledger");
}
} // namespace fsb
