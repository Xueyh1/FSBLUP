// Compare four phenotypes with identical training IDs, design, weights and
// kernel.
#include "cache.hpp"
#include "trait_plan.hpp"
#include <iomanip>
#include <iostream>
#include <sys/resource.h>

using namespace fsb;

int main(int argc, char **argv) {
  try {
    require(argc == 6, "usage: trait_plan CACHE OUTPUT "
                       "rebuild|operator|nystrom stream|resident PANEL");
    const string mode = argv[3], storage = argv[4];
    require(mode == "rebuild" || mode == "operator" || mode == "nystrom",
            "unknown fit mode");
    require(storage == "resident" || storage == "stream",
            "unknown cache storage");
    fs::path out = argv[2];
    require(fs::create_directories(out), "output directory already exists");
    FitOptions opts;
    opts.design_panel = integer(argv[5], 1);
    opts.preconditioner = "nystrom";
    opts.rank = 24;
    opts.varcomp = "fixed";
    opts.lambda = .7;
    opts.memory_mb = 768;
    auto start = std::chrono::steady_clock::now();
    Cache c(argv[1], opts.memory_mb);
    c.streaming = storage == "stream";
    c.resident = !c.streaming;
    const auto &ids = c.ped.ids;
    const size_t n = ids.size(), nt = std::min<size_t>(800, n / 2), p = 8;
    uvec train = arma::regspace<uvec>(0, nt - 1);
    mat design(n, p, arma::fill::ones), phen(nt, 4);
    for (size_t j = 1; j < p; ++j)
      for (size_t i = 0; i < n; ++i)
        design(i, j) = std::sin((i + 1) * (j + .3));
    for (size_t j = 0; j < phen.n_cols; ++j)
      for (size_t i = 0; i < nt; ++i)
        phen(i, j) = std::cos((j + .14) * (i + 1)) + .11 * design(i, 2);
    auto make = [&]() {
      auto pop = c.prepare(ids, .25, .5, PdPolicy::strict, opts.memory_mb);
      return pop.restrict(ids, train, opts.memory_mb,
                          solver_workspace(nt, n, p, opts) / 1048576.,
                          opts.rank);
    };
    std::optional<TrainKernel> kernel;
    PreparedTraitFit fit;
    FitAudit setup;
    if (mode == "operator")
      kernel = make();
    if (mode == "nystrom")
      fit = prepare_trait_fits(make(), design.rows(train), design, opts, setup);
    size_t mv = setup.matvec, rhs = 0;
    double worst = 0, prec = setup.prec_seconds;
    for (size_t t = 0; t < phen.n_cols; ++t) {
      FitAudit a;
      auto m = fit ? fit(phen.col(t), a)
                   : fit_operator(kernel ? *kernel : make(), design.rows(train),
                                  design, phen.col(t), opts, a);
      mv += a.matvec;
      rhs += a.rhs;
      worst = std::max(worst, a.residual_ratio);
      prec += a.prec_seconds;
      write_file(out / (std::to_string(t) + ".tsv"), [&](std::ostream &f) {
        f << "id\tu\tyhat\n";
        for (size_t i = 0; i < n; ++i)
          f << ids[i] << '\t' << m.u[i] << '\t' << m.yhat[i] << '\n';
      });
    }
    rusage r{};
    getrusage(RUSAGE_SELF, &r);
    write_file(out / "cost.tsv", [&](std::ostream &f) {
      f << "N\ttrain\tphenotypes\tmatvec\trhs\tfeature_bytes\tverified_"
           "bytes\tpreconditioner_s\twall_s\tpeak_RSS_KiB\tmax_true_residual_"
           "over_tolerance\n"
        << n << '\t' << nt << '\t' << phen.n_cols << '\t' << mv << '\t' << rhs
        << '\t' << c.io.bytes.load() << '\t' << c.verified_bytes << '\t' << prec
        << '\t'
        << std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                         start)
               .count()
        << '\t' << r.ru_maxrss << '\t' << worst << '\n';
    });
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
