// Independent estimators with two different reference masks and four responses.
#include "cache.hpp"
#include "trait_plan.hpp"
#include <iomanip>
#include <iostream>
using namespace fsb;

int main(int argc, char **argv) {
  try {
    require(argc == 3 || argc == 4,
            "trait_variance CACHE OUT [bounded|paired|interior|positive-face]");
    const string variant = argc == 4 ? argv[3] : "original";
    require(variant == "original" || variant == "bounded" ||
                variant == "paired" || variant == "interior" ||
                variant == "positive-face",
            "unknown response case");
    const bool paired = variant == "paired";
    const fs::path out = argv[2];
    require(fs::create_directory(out), "output already exists");
    Cache cache(argv[1], 128);
    cache.streaming = true;
    const auto &ids = cache.ped.ids;
    const size_t n = ids.size(), traits = 4;
    const auto pop = cache.prepare(ids, .2, .5, PdPolicy::strict, 128);
    mat x(n, 3, arma::fill::ones), ys(n, traits);
    for (size_t i = 0; i < n; ++i) {
      x(i, 1) = std::sin(i * .54);
      x(i, 2) = std::cos(i * .71);
      for (size_t j = 0; j < traits; ++j)
        ys(i, j) = i % 3 == j % 2
                       ? NAN
                       : std::sin((i + 1) * (.42 + j * .22)) + .15 * x(i, 2);
    }
    // A follow-up case uses the two responses that completed individually
    // under the first Hutchinson budget; the second member changes units.
    if (paired) {
      ys.col(0) = ys.col(2);
      ys.col(2) *= 2;
      ys.col(3) = 2 * ys.col(1);
    }
    if (variant == "interior" || variant == "positive-face") {
      for (size_t t = 0; t < traits; ++t) {
        uvec rows = arma::find_finite(ys.col(t));
        auto kernel = pop.restrict(ids, rows, 128);
        mat q = arma::null(x.rows(rows).t());
        vec lambda;
        mat u;
        require(arma::eig_sym(lambda, u, q.t() * kernel.apply(q)),
                "cannot build spectral response");
        // Each independent contrast has squared amplitude lambda_i + 0.5.
        // The exact REML score then vanishes at Vu=1, Ve=0.5 in both masks.
        vec z = arma::sqrt(lambda + .5);
        for (size_t i = 0; i < z.n_elem; ++i)
          if ((i + t / 2) % (2 + t / 2) == 1)
            z[i] *= -1;
        if (variant == "positive-face") {
          z.zeros();
          z.tail(1).fill((1 + t) * std::sqrt(double(z.n_elem)));
        }
        vec column = ys.col(t);
        column.elem(rows) = q * u * z + .15 * vec(x.col(2)).elem(rows);
        ys.col(t) = std::move(column);
      }
    }
    std::ofstream results(out / "state.tsv"),
        predictions(out / "predictions.tsv");
    results.exceptions(std::ios::badbit | std::ios::failbit);
    predictions.exceptions(std::ios::badbit | std::ios::failbit);
    results << std::setprecision(17)
            << "estimator\ttrace\tpreconditioner\tmode\ttrait\tntrain\tstatus\t"
               "Vu\tVe\tlik\tprobes\tmatvec\trhs\n";
    predictions
        << std::setprecision(17)
        << "estimator\ttrace\tpreconditioner\tmode\ttrait\tid\tu\tyhat\n";
    std::cout << "estimator\ttrace\tpreconditioner\tsuccessful_pairs\tmax_"
                 "du\tmax_dyhat\tmax_dVu\tmax_dVe\tmax_dLik\n";
    bool mismatch = false;
    for (string estimator : {"ai-reml", "em-reml"})
      for (string trace : {"exact", "hutchinson"})
        for (string prec : {"jacobi", "nystrom"}) {
          FitOptions o;
          o.varcomp = estimator;
          o.trace = trace;
          o.preconditioner = prec;
          o.rank = 6;
          o.max_reml =
              variant != "original" && trace == "hutchinson" ? 200 : 20000;
          if (variant == "interior") {
            o.initial_g = 1;
            o.initial_e = .5;
            o.probe_lanczos = true;
          }
          if (variant == "positive-face") {
            o.initial_e = .0001;
            o.initial_g = 1;
            o.probe_lanczos = true;
          }
          o.memory_mb = 128;
          o.seed = 42;
          o.max_probes = 128;
          o.probes = 32;
          o.slq_depth = 16;
          o.mc_tol = .1;
          std::vector<std::optional<Model>> separate(traits);
          std::vector<double> independent_lik(traits, NAN);
          auto record = [&](const string &mode, size_t j, const Model *m,
                            const FitAudit &a, const string &error) {
            const uvec rows = arma::find_finite(ys.col(j));
            results << estimator << '\t' << trace << '\t' << prec << '\t'
                    << mode << '\t' << j << '\t' << rows.n_elem << '\t'
                    << (m ? m->status : error) << '\t' << (m ? m->vu : NAN)
                    << '\t' << (m ? m->ve : NAN) << '\t'
                    << (m ? a.final_lik : NAN) << '\t' << a.probes << '\t'
                    << a.matvec << '\t' << a.rhs << '\n';
            results.flush();
            if (m)
              for (size_t i = 0; i < n; ++i)
                predictions << estimator << '\t' << trace << '\t' << prec
                            << '\t' << mode << '\t' << j << '\t' << ids[i]
                            << '\t' << m->u[i] << '\t' << m->yhat[i] << '\n';
          };
          for (size_t j = 0; j < traits; ++j) {
            uvec rows = arma::find_finite(ys.col(j));
            vec y = ys.col(j);
            FitAudit a;
            try {
              auto kernel = pop.restrict(ids, rows, o.memory_mb);
              separate[j] =
                  fit_operator(kernel, x.rows(rows), x, y.elem(rows), o, a);
              independent_lik[j] = a.final_lik;
              record("independent", j, &*separate[j], a, "");
            } catch (const std::exception &e) {
              record("independent", j, nullptr, a, e.what());
            }
          }
          size_t complete = 0;
          double du = 0, dh = 0, dg = 0, de = 0, dl = 0;
          try {
            auto batch = fit_trait_groups(pop, ids, x, ys, o, 2);
            for (size_t j = 0; j < traits; ++j) {
              auto &b = batch.fits[j];
              record("group", j, &b, batch.audits[j], "");
              if (!separate[j]) {
                mismatch = true;
                continue;
              }
              const auto &a = *separate[j];
              mismatch = mismatch || a.status != b.status;
              du = std::max(du, arma::abs(a.u - b.u).max());
              dh = std::max(dh, arma::abs(a.yhat - b.yhat).max());
              dg = std::max(dg, std::abs(a.vu - b.vu));
              de = std::max(de, std::abs(a.ve - b.ve));
              dl = std::max(
                  dl, std::abs(independent_lik[j] - batch.audits[j].final_lik));
              ++complete;
            }
          } catch (const std::exception &e) {
            if (std::all_of(separate.begin(), separate.end(),
                            [](const auto &m) { return bool(m); }))
              mismatch = true;
            for (size_t j = 0; j < traits; ++j)
              record("group-error", j, nullptr, FitAudit{}, e.what());
          }
          mismatch = mismatch || std::max({du, dh, dg, de, dl}) > 1e-8;
          std::cout << estimator << '\t' << trace << '\t' << prec << '\t'
                    << complete << '\t' << du << '\t' << dh << '\t' << dg
                    << '\t' << de << '\t' << dl << std::endl;
        }
    results.close();
    predictions.close();
    require(!mismatch,
            "group status or numerical result differs from individual fit");
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
