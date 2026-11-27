// Deliberately supply a singular training kernel directly (CLI fusion adds
// jitter).
#include "core.hpp"
#include <iostream>
int main() {
  using namespace fsb;
  try {
    mat k = arma::diagmat(vec{0, 1, 2, 4}), x(4, 1, arma::fill::ones);
    uvec t = {0, 1, 2, 3};
    std::cout << "trace\tmethod\tstatus\tVu\tVe\n";
    for (string method : {"ai-reml", "em-reml"})
      for (string trace : {"exact", "hutchinson"}) {
        FitOptions opt;
        opt.varcomp = method;
        opt.trace = trace;
        FitAudit audit;
        auto fit = fit_model(k, x, vec{1, -1, 0, 0}, t, opt, audit);
        require(fit.vu == 0 && fit.ve > 0 && fit.u.is_finite(),
                "singular kernel zero boundary");
        std::cout << trace << '\t' << method << '\t' << fit.status << '\t'
                  << fit.vu << '\t' << fit.ve << '\n';
      }
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
