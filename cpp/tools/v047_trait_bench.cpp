// Separate single-response models on two pairs of identical reference masks.
#include "cache.hpp"
#include "trait_plan.hpp"
#include <iostream>
#include <sys/resource.h>
extern "C" int openblas_get_num_threads();
using namespace fsb;
int main(int argc, char **argv) {
  try {
    require(argc == 7, "trait_bench CACHE OUTPUT stream|resident WIDTH WORKERS "
                       "independent|group");
    fs::path out = argv[2];
    require(fs::create_directories(out), "output already exists");
    const bool streamed = string(argv[3]) == "stream";
    const auto width = size_t(std::stoul(argv[4])),
               workers = size_t(std::stoul(argv[5]));
    const string mode = argv[6];
    require((streamed || string(argv[3]) == "resident") &&
                (mode == "group" || mode == "independent" ||
                 mode == "rebuild" || mode == "operator"),
            "unknown storage or fit mode");
    FitOptions opt;
    opt.memory_mb = 128;
    opt.varcomp = "fixed";
    opt.lambda = .7;
    opt.preconditioner = "nystrom";
    opt.rank = 12;
    opt.design_panel = width;
    auto start = std::chrono::steady_clock::now();
    Cache cache(argv[1], opt.memory_mb);
    cache.streaming = streamed;
    cache.resident = !streamed;
    const auto &ids = cache.ped.ids;
    const size_t n = ids.size(), p = 16, nt = n / 4, traits = 4;
    mat x(n, p, arma::fill::ones), y(n, traits);
    for (size_t i = 0; i < n; ++i) {
      for (size_t j = 1; j < p; ++j)
        x(i, j) = std::sin((i + .4) * (j + .327));
      for (size_t t = 0; t < traits; ++t)
        y(i, t) = (i >= t % 2 && i < t % 2 + nt)
                      ? std::cos((t + .52) * (i + 1)) + .113 * x(i, 3)
                      : NAN;
    }
    auto make_population = [&] {
      return cache.prepare(ids, .25, .5, PdPolicy::strict, opt.memory_mb);
    };
    std::optional<PopulationKernel> pop;
    if (mode != "rebuild")
      pop = make_population();
    std::vector<Model> fits;
    std::vector<FitAudit> audits;
    size_t actual_workers = 1, actual_panel = width, group_count = 0,
           setups = 0, mv = 0, rhs = 0;
    double prec = 0, worst = 0;
    if (mode != "group") {
      std::map<std::vector<arma::uword>, TrainKernel> shared;
      require(width > 0, "baseline independent run needs numeric panel");
      for (size_t t = 0; t < traits; ++t) {
        uvec rows = arma::find_finite(y.col(t));
        vec column = y.col(t);
        FitAudit a;
        if (mode == "rebuild")
          pop = make_population();
        auto restrict = [&] {
          return pop->restrict(ids, rows, opt.memory_mb,
                               solver_workspace(nt, n, p, opt) / 1048576.,
                               std::max(width, size_t(opt.rank)));
        };
        std::optional<TrainKernel> local;
        const TrainKernel *kernel;
        if (mode == "operator") {
          std::vector<arma::uword> key(rows.begin(), rows.end());
          auto it = shared.find(key);
          if (it == shared.end())
            it = shared.emplace(std::move(key), restrict()).first;
          kernel = &it->second;
        } else {
          local = restrict();
          kernel = &*local;
        }
        fits.push_back(
            fit_operator(*kernel, x.rows(rows), x, column.elem(rows), opt, a));
        audits.push_back(std::move(a));
        ++setups;
      }
    } else {
#ifdef FSBLUP_PRIOR_API
      throw std::runtime_error("prior API has no mask-group driver");
#else
      auto batch = fit_trait_groups(*pop, ids, x, y, opt, workers);
      fits = std::move(batch.fits);
      audits = std::move(batch.audits);
      group_count = batch.groups.size();
      for (const auto &group : batch.groups) {
        mv += group.setup.matvec;
        rhs += group.setup.rhs;
        prec += group.setup.prec_seconds;
        actual_workers = std::max(actual_workers, group.workers);
        ++setups;
      }
      actual_panel = audits.front().actual_design_panel;
      for (const auto &a : audits)
        require(a.actual_design_panel == actual_panel, "inconsistent panel");
#endif
    }
    for (const auto &a : audits) {
      mv += a.matvec;
      rhs += a.rhs;
      prec += a.prec_seconds;
      worst = std::max(worst, a.residual_ratio);
    }
    double wall =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
            .count();
    rusage rss{};
    getrusage(RUSAGE_SELF, &rss);
    write_file(out / "cost.tsv", [&](std::ostream &f) {
      f << "n\ttrain\tp\tmasks\tsetups\tworkers\tblas_"
           "threads\tpanel\tmatvec\trhs\tfeature_bytes\treads\tread_s\tdecode_"
           "s\tpreconditioner_s\twall_s\tpeak_RSS_KiB\ttrue_ratio\tverified_"
           "bytes\n"
        << n << '\t' << nt << '\t' << p << '\t' << group_count << '\t' << setups
        << '\t' << actual_workers << '\t' << openblas_get_num_threads() << '\t'
        << actual_panel << '\t' << mv << '\t' << rhs << '\t'
        << cache.io.bytes.load() << '\t' << cache.io.reads.load() << '\t'
        << cache.io.read_ns.load() * 1e-9 << '\t'
        << cache.io.decode_ns.load() * 1e-9 << '\t' << prec << '\t' << wall
        << '\t' << rss.ru_maxrss << '\t' << worst << '\t'
        << cache.verified_bytes << '\n';
    });
    write_file(out / "predictions.tsv", [&](std::ostream &f) {
      f << "trait\tid\tu\tyhat\tVu\tVe\n";
      for (size_t t = 0; t < traits; ++t)
        for (size_t i = 0; i < n; ++i)
          f << t << '\t' << ids[i] << '\t' << fits[t].u[i] << '\t'
            << fits[t].yhat[i] << '\t' << fits[t].vu << '\t' << fits[t].ve
            << '\n';
    });
    require(worst <= 1, "post-fit true residual exceeds solver tolerance");
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
