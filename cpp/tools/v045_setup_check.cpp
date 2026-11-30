// Link against each release's own core. The data directory is tests/data.
#include "cache.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <malloc.h>
#include <unistd.h>
using namespace fsb;
static size_t count_entries(const fs::path &p) {
  return std::distance(fs::directory_iterator(p), fs::directory_iterator());
}
static int kib(const string &key) {
  std::ifstream f("/proc/self/smaps_rollup");
  string line;
  while (std::getline(f, line))
    if (line.rfind(key + ":", 0) == 0)
      return std::stoi(line.substr(line.find(':') + 1));
  return -1;
}
int main(int argc, char **argv) {
  try {
    if (argc == 3 && string(argv[1]) == "product") {
      Cache cache(argv[2], 256);
      mat x(cache.ped.ids.size(), 3);
      for (size_t j = 0; j < x.n_rows; ++j) {
        uint64_t h = 14695981039346656037ULL;
        for (unsigned char b : cache.ped.ids[j])
          h = (h ^ b) * 1099511628211ULL;
        for (size_t k = 0; k < x.n_cols; ++k)
          x(j, k) = double((h >> (k * 16)) & 65535) / 32768. - 1;
      }
      mat y = cache.ped.apply(x);
      std::cout << std::setprecision(17) << "id\ty1\ty2\ty3\n";
      for (size_t j = 0; j < x.n_rows; ++j)
        std::cout << cache.ped.ids[j] << '\t' << y(j, 0) << '\t' << y(j, 1)
                  << '\t' << y(j, 2) << '\n';
      return 0;
    }
    require(argc == 5 && string(argv[1]) == "repeat",
            "product CACHE or repeat FIXTURES NEW_DIRECTORY ITERATIONS");
    fs::path data = argv[2], root = argv[3];
    int cycles = std::stoi(argv[4]);
    require(fs::create_directory(root), "lifetime output exists");
    std::ofstream(root / "bad-snp") << "ID\tSNP\n001\t9\n";
    auto exercise = [&]() {
      for (bool valid : {true, false}) {
        auto dir = root / (valid ? "complete" : "partial");
        fs::create_directory(dir);
        bool failed = false;
        try {
          prepare_cache(data / "ped.tsv",
                        valid ? data / "snp.tsv" : root / "bad-snp",
                        data / "omics.tsv", false, dir, 128, true);
          Cache c(dir, 128);
          require(c.ped.diag.is_finite(), "invalid topology");
        } catch (const std::exception &e) {
          if (valid)
            throw;
          failed = true;
        }
        require(valid != failed, "failure injection missed");
        fs::remove_all(dir);
      }
    };
    for (int j = 0; j < 8; ++j)
      exercise();
    auto fds = count_entries("/proc/self/fd"),
         threads = count_entries("/proc/self/task");
    std::cout << "iteration\tallocated_bytes\trss_KiB\tpss_KiB\tfds\tthreads\n";
    for (int j = 0; j <= cycles; ++j) {
      if (j)
        exercise();
      if (j % 10 == 0 || j == cycles) {
        require(fds == count_entries("/proc/self/fd") &&
                    threads == count_entries("/proc/self/task"),
                "resource count grew");
        std::cout << j << '\t' << mallinfo2().uordblks << '\t' << kib("Rss")
                  << '\t' << kib("Pss") << '\t' << fds << '\t' << threads
                  << '\n';
      }
    }
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
