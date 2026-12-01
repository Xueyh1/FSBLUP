#include "cache.hpp"
#include "review_cache.hpp"
#include "trait_plan.hpp"
#include <dirent.h>
#include <fstream>
#include <future>
#include <iostream>
#include <malloc.h>
#include <sys/syscall.h>
#include <thread>
#include <unistd.h>
using namespace fsb;
namespace {
struct Scratch {
  fs::path path =
      fs::temp_directory_path() / ("fsblup-traits-" + std::to_string(getpid()));
  Scratch() {
    require(fs::create_directory(path), "trait test directory exists");
  }
  ~Scratch() {
    std::error_code error;
    fs::remove_all(path, error);
  }
};
size_t threads() {
  return std::distance(fs::directory_iterator("/proc/self/task"),
                       fs::directory_iterator());
}
size_t open_fds() {
  auto close = [](DIR *p) { closedir(p); };
  std::unique_ptr<DIR, decltype(close)> dir(opendir("/proc/self/fd"), close);
  require(bool(dir), "cannot enumerate open descriptors");
  const string probe = std::to_string(dirfd(dir.get()));
  size_t count = 0;
  while (auto *item = readdir(dir.get())) {
    string name(item->d_name);
    if (name != "." && name != ".." && name != probe)
      ++count;
  }
  return count;
}
template <typename Predicate> void wait_until(Predicate ready) {
  const auto deadline =
      std::chrono::steady_clock::now() + std::chrono::milliseconds(100);
  while (!ready() && std::chrono::steady_clock::now() < deadline)
    std::this_thread::sleep_for(std::chrono::milliseconds(2));
}
size_t baseline_threads() {
  // Start sanitizer/pthread services. Only count them after this known
  // joined worker's kernel task entry has disappeared.
  pid_t tid = 0;
  std::thread([&] { tid = syscall(SYS_gettid); }).join();
  const auto path = fs::path("/proc/self/task") / std::to_string(tid);
  wait_until([&] { return !fs::exists(path); });
  require(!fs::exists(path),
          "joined baseline worker persisted in /proc/self/task");
  return threads();
}
struct ResourceSample {
  size_t files, tasks, first_files, first_tasks;
};
ResourceSample sample_resources(size_t expected_tasks) {
  ResourceSample result{};
  result.files = result.first_files = open_fds();
  result.tasks = result.first_tasks = threads();
  if (result.tasks != expected_tasks) {
    wait_until([&] { return (result.tasks = threads()) == expected_tasks; });
    result.files = open_fds();
  }
  return result;
}
long kib(const string &field) {
  std::ifstream f("/proc/self/smaps_rollup");
  string line;
  while (std::getline(f, line))
    if (line.rfind(field + ":", 0) == 0)
      return std::stol(line.substr(field.size() + 1));
  return -1;
}
void equal(const Model &a, const Model &b) {
  require(arma::approx_equal(a.u, b.u, "absdiff", 1e-8) &&
              arma::approx_equal(a.yhat, b.yhat, "absdiff", 1e-8) &&
              std::abs(a.vu - b.vu) < 1e-8 && std::abs(a.ve - b.ve) < 1e-8,
          "trait result differs from independent fit");
}
} // namespace
int main(int argc, char **argv) {
  try {
    require(argc == 2 || argc == 3, "usage: trait_group_test DATA [cycles]");
    Scratch scratch;
    auto file = scratch.path / "cache";
    fs::create_directory(file);
    fs::path data = argv[1];
    prepare_cache(data / "ped.tsv", data / "snp.tsv", data / "omics.tsv", false,
                  file, 64, true);
    Ids ids;
    PopulationKernel pop;
    {
      Cache cache(file, 64);
      cache.streaming = true;
      ids = cache.ped.ids;
      pop = cache.prepare(ids, .2, .5, PdPolicy::strict, 64);
    }
    size_t n = ids.size();
    mat x(n, 3), traits(n, 4);
    for (size_t i = 0; i < n; ++i) {
      x(i, 0) = 1;
      x(i, 1) = std::sin(i * .54);
      x(i, 2) = std::cos(i * .71);
      for (size_t t = 0; t < traits.n_cols; ++t)
        traits(i, t) = i % 3 == t % 2 ? NAN
                                      : std::sin((i + 1) * (.42 + t * .22)) +
                                            .15 * x(i, 2);
    }
    FitOptions opt;
    opt.memory_mb = 64;
    opt.varcomp = "fixed";
    opt.lambda = .7;
    opt.preconditioner = "nystrom";
    opt.rank = 6;
    opt.design_panel = 0;
    auto check_batch = [&](const FitOptions &opts) {
      auto batch = fit_trait_groups(pop, ids, x, traits, opts, 8);
      require(batch.groups.size() == 2, "different reference masks merged");
      for (const auto &g : batch.groups) {
        require(g.traits.size() == 2 && g.setup.matvec == 6 && g.workers >= 1,
                "basis setup count");
        for (auto t : g.traits) {
          uvec rows = arma::find_finite(traits.col(t));
          require(arma::all(rows == g.train), "invalid group members");
          vec full = traits.col(t);
          FitAudit independent;
          auto op = pop.restrict(ids, rows, 64);
          auto fit = fit_operator(op, x.rows(rows), x, full.elem(rows), opts,
                                  independent);
          equal(fit, batch.fits[t]);
          require(batch.audits[t].residual_ratio <= 1, "trait solve residual");
        }
      }
      return batch.fits;
    };
    const size_t service_threads = baseline_threads();
    auto expected = check_batch(opt);
    auto exact = opt;
    exact.varcomp = "ai-reml";
    exact.trace = "exact";
    check_batch(exact);
    // Replacing the directory leaves existing prepared products attached to
    // the authenticated old inode. A newly opened cache sees the new content.
    fs::rename(file, scratch.path / "old");
    fs::create_directory(file);
    Table snps = read_table(data / "snp.tsv");
    write_file(scratch.path / "alternate-S", [&](std::ostream &s) {
      for (size_t j = 0; j < snps.header.size(); ++j)
        s << (j ? "\t" : "") << snps.header[j];
      s << '\n';
      for (size_t i = 0; i < n; ++i) {
        s << snps.rows[i][0];
        for (size_t j = 1; j < snps.header.size(); ++j)
          s << '\t' << snps.rows[(i + 1) % n][j];
        s << '\n';
      }
    });
    prepare_cache(data / "ped.tsv", scratch.path / "alternate-S",
                  data / "omics.tsv", false, file, 64, true);

    auto future = std::async(std::launch::async, [&]() {
      return fit_trait_groups(pop, ids, x, traits, opt, 1);
    });
    auto retained = future.get();
    for (size_t j = 0; j < expected.size(); ++j)
      equal(retained.fits[j], expected[j]);
    PopulationKernel other;
    {
      Cache current(file, 64);
      current.resident = true;
      other = current.prepare(ids, .2, .5, PdPolicy::strict, 64);
    }
    auto different = fit_trait_groups(other, ids, x, traits, opt, 1);
    require(arma::abs(different.fits[0].u - expected[0].u).max() > 1e-6,
            "replaced cache test lacks sensitivity");
    auto bad = traits;
    bad.col(1).fill(NAN);
    bool failed = false;
    try {
      fit_trait_groups(pop, ids, x, bad, opt, 2);
    } catch (const std::runtime_error &) {
      failed = true;
    }
    require(failed, "empty mask accepted");
    uvec rows = arma::find_finite(traits.col(0));
    FitAudit setup;
    vec response = traits.col(0);
    auto immutable = prepare_trait_fits(other.restrict(ids, rows, 64),
                                        x.rows(rows), x, opt, setup);
    {
      auto from_cv = exact;
      from_cv.cv_checkpoint = std::make_shared<ProbeCheckpoint>();
      from_cv.cv_checkpoint->fingerprint = "response-specific";
      from_cv.read_cv_checkpoint = true;
      std::weak_ptr<ProbeCheckpoint> previous = from_cv.cv_checkpoint;
      FitAudit initial;
      auto fit = prepare_trait_fits(pop.restrict(ids, rows, 64), x.rows(rows),
                                    x, from_cv, initial);
      from_cv.cv_checkpoint.reset();
      from_cv.read_cv_checkpoint = false;
      require(previous.expired(),
              "multi-response plan retained a CV checkpoint");
      for (size_t t : {0, 2}) {
        vec y = traits.col(t);
        FitAudit a, b;
        auto separate = fit_operator(pop.restrict(ids, rows, 64), x.rows(rows),
                                     x, y.elem(rows), from_cv, a);
        equal(fit(y.elem(rows), b), separate);
      }
    }
    {
      std::fstream f(file / "G.bin",
                     std::ios::binary | std::ios::out | std::ios::in);
      char v;
      f.get(v);
      f.seekp(0);
      f.put(v ^ 1);
    }
    fs::last_write_time(file / "G.bin", fs::last_write_time(file / "G.bin") +
                                            std::chrono::seconds(2));
    failed = false;
    try {
      FitAudit a;
      immutable(response.elem(rows), a);
    } catch (const std::runtime_error &e) {
      failed = string(e.what()).find("payload changed") != string::npos;
    }
    require(failed, "mutated cache was used");
    size_t cycles = argc == 3 ? std::stoul(argv[2]) : 2;
    auto iterate = [&]() {
      auto result = fit_trait_groups(pop, ids, x, traits, opt, 2);
      for (size_t j = 0; j < expected.size(); ++j)
        equal(result.fits[j], expected[j]);
      try {
        FitAudit a;
        immutable(response.elem(rows), a);
      } catch (const std::runtime_error &) {
        return;
      }
      throw std::runtime_error("invalid snapshot promoted");
    };
    for (int j = 0; j < 4; ++j)
      iterate();
    const size_t files = open_fds();
    // Positive controls: keep a descriptor and a live worker until after
    // the bounded check. Both must remain visible to the sampler.
    {
      std::ifstream held("/dev/null");
      require(bool(held), "cannot open descriptor control");
      std::promise<void> started;
      auto ready = started.get_future();
      std::future<void> worker;
      // On sampler error, destroying the promise releases the worker before
      // the worker future is destroyed and joined.
      std::promise<void> stop;
      worker =
          std::async(std::launch::async, [done = stop.get_future(), &started] {
            started.set_value();
            done.wait();
          });
      ready.wait();
      auto sample = sample_resources(service_threads);
      stop.set_value();
      worker.get();
      require(sample.files == files + 1 && sample.tasks > service_threads,
              "sampler missed a live descriptor or worker");
    }
    std::cout << "cycles\tfd\tthreads\tallocated_bytes\trss_KiB\tpss_"
                 "KiB\tfirst_fd\tfirst_threads\n";
    for (size_t j = 0; j <= cycles; ++j) {
      if (j)
        iterate();
      if (j % 25 == 0 || j == cycles) {
        auto sample = sample_resources(service_threads);
        std::cout << j << '\t' << sample.files << '\t' << sample.tasks << '\t'
                  << mallinfo2().uordblks << '\t' << kib("Rss") << '\t'
                  << kib("Pss") << '\t' << sample.first_files << '\t'
                  << sample.first_tasks << '\n';
        if (sample.first_files != files ||
            sample.first_tasks != service_threads || sample.files != files ||
            sample.tasks != service_threads)
          std::cerr << "cycle=" << j << " expected_fd=" << files
                    << " observed_fd=" << sample.first_files
                    << " final_fd=" << sample.files
                    << " expected_threads=" << service_threads
                    << " observed_threads=" << sample.first_tasks
                    << " final_threads=" << sample.tasks << '\n';
        require(sample.first_files == files && sample.files == files,
                "trait batch descriptor count changed");
        require(sample.tasks == service_threads,
                "trait worker count did not return to baseline within 100 ms");
      }
    }
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
