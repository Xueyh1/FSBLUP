#include "cache.hpp"
#include "trait_plan.hpp"
#include <future>
#include <sched.h>

extern "C" int openblas_get_num_threads();
namespace fsb {
TraitBatch fit_trait_groups(const PopulationKernel &population, const Ids &ids,
                            const mat &design, const mat &responses,
                            FitOptions options, size_t requested_workers) {
  require(ids.size() == design.n_rows && ids.size() == responses.n_rows &&
              responses.n_cols && requested_workers && !responses.has_inf(),
          "invalid trait batch dimensions, workers, or infinite response");
  unique_ids(ids);
  const size_t n = ids.size(), p = design.n_cols, traits = responses.n_cols;
  const double reserved =
      8. * traits * (3. * n + p) / 1048576. + population.retained_mib;
  require(reserved < options.memory_mb,
          "trait batch outputs and masks exceed --memory-mb");
  std::map<std::vector<arma::uword>, std::vector<size_t>> groups;
  for (size_t t = 0; t < traits; ++t) {
    uvec rows = arma::find_finite(responses.col(t));
    require(rows.n_elem > p, "trait has insufficient reference rows");
    groups[{rows.begin(), rows.end()}].push_back(t);
  }
  cpu_set_t mask;
  require(sched_getaffinity(0, sizeof(mask), &mask) == 0,
          "cannot determine CPU affinity for trait workers");
  const size_t cpus = CPU_COUNT(&mask),
               blas = std::max(1, openblas_get_num_threads());
  require(cpus >= blas, "BLAS threads exceed available CPUs for trait batch");
  TraitBatch result;
  result.fits.resize(traits);
  result.audits.resize(traits);
  options.streamed_design = population.streamed_design;
  for (auto &[key, members] : groups) {
    const uvec train(key);
    size_t workers = std::min({requested_workers, cpus / blas, members.size()});
    PreparedTraitFit fit;
    FitAudit setup;
    for (; workers > 0; --workers) {
      FitOptions local = options;
      local.memory_mb = (options.memory_mb - reserved) / workers;
      local.design_panel = design_panel_width(train.n_elem, n, p, local);
      const double work =
          solver_workspace(train.n_elem, n, p, local) / 1048576.;
      try {
        if (work >= local.memory_mb)
          throw CertificationUnavailable(
              "one trait solver workspace exceeds its memory share");
        size_t panel = local.design_panel;
        if (local.trace == "hutchinson")
          panel = std::max({panel, local.batch, size_t(local.trace_rank)});
        if (local.preconditioner == "nystrom")
          panel = std::max(panel, size_t(local.rank));
        auto kernel = population.restrict(
            ids, train, local.memory_mb + population.retained_mib, work, panel);
        fit = prepare_trait_fits(std::move(kernel), design.rows(train), design,
                                 local, setup);
        break;
      } catch (const CertificationUnavailable &) {
        if (workers == 1)
          throw;
      }
    }
    auto stripe = [&](size_t first) {
      for (size_t i = first; i < members.size(); i += workers) {
        size_t t = members[i];
        vec y = responses.col(t);
        result.fits[t] = fit(y.elem(train), result.audits[t]);
      }
    };
    std::vector<std::future<void>> tasks;
    for (size_t w = 1; w < workers; ++w)
      tasks.push_back(std::async(std::launch::async, stripe, w));
    stripe(0);
    for (auto &task : tasks)
      task.get();
    result.groups.push_back({train, members, workers, blas, std::move(setup)});
  }
  return result;
}
} // namespace fsb
