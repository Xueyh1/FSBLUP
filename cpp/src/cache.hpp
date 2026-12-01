#pragma once
#include "core.hpp"
#include <atomic>
namespace fsb {
struct CacheIO;
struct PedigreeOperator {
  Ids ids;
  std::vector<long> sire, dam;
  vec diag, d;
  size_t parent_queries = 0, distinct_pairs = 0, parent_hits = 0,
         parent_evictions = 0, parent_cache_bytes = 0;
  double setup_seconds = 0;
  PedigreeOperator() = default;
  explicit PedigreeOperator(const Table &, size_t parent_cache_slots = 8192);
  mat apply(mat x) const;
  std::function<mat(const mat &)>
  restricted(const uvec &rows, double available_bytes = INFINITY,
             CacheIO *io = nullptr, const uvec *local_train = nullptr) const;
};
struct CacheIO {
  std::atomic<size_t> ped_ancestors{0}, ped_request{0}, ped_width{0},
      ped_bytes{0}, ped_splits{0};
  std::atomic<size_t> requested_rhs{0}, actual_panel{0}, planned_panel{0},
      peak_temporary_bytes{0}, split_calls{0}, coefficient_bytes{0};
  std::atomic<uint64_t> pedigree_ns{0}, pedigree_rhs{0};
  std::atomic<uint64_t> phase_bytes[4]{};
  std::atomic<uint64_t> bytes{0}, reads{0}, read_ns{0}, decode_ns{0};
};
class CachedFile;
struct FeatureFile {
  std::shared_ptr<const CachedFile> backing;
  fs::path path;
  Ids ids;
  size_t columns;
  GrmMethod method = GrmMethod::legacy;
  vec diag;
  mat lookup;
  size_t stride = 0;
  void read(std::ifstream &, size_t rows, double *dest, CacheIO &) const;
  mat apply(const mat &x, size_t block, CacheIO &io, const uvec *subset,
            double available_bytes) const;
};
using Product = std::function<mat(const mat &)>;
struct ProductPair {
  Product train, cross;
};
struct PanelShape {
  size_t rhs, rows, bytes;
};
PanelShape rhs_shape(size_t m, size_t n, size_t request, size_t preferred_rows,
                     double available);
struct FeatureWorkspace {
  size_t block;
  bool keep;
  double minimum_bytes, planned_bytes;
};
FeatureWorkspace feature_workspace(size_t genomic, size_t omics, size_t train,
                                   size_t targets, size_t rhs, bool stream,
                                   bool resident, double available_bytes);
struct PopulationKernel {
  Ids ids;
  vec diagonal;
  std::function<mat(const mat &)> apply;
  std::vector<PdBlock> diagnostics;
  std::function<std::function<mat(const mat &)>(const uvec &, double)>
      train_apply;
  double retained_mib = 0;
  std::function<ProductPair(const uvec &, const uvec &, const uvec &, double,
                            size_t)>
      common_products;
  size_t active_count = 0, pedigree_bound = 0;
  string certification = "operator", fallback_reason = "";
  double certification_mib = 0;
  bool scalar_identity = false;
  bool streamed_design = false;
  Calibration calibration;
  TrainKernel restrict(const Ids &targets, const uvec &train, double cap,
                       double solver_mib = 0, size_t rhs_panel = 32) const;
};
struct CacheStorage;
struct Cache {
private:
  std::shared_ptr<CacheStorage> storage;
  explicit Cache(std::shared_ptr<CacheStorage>);
  PopulationKernel prepare_snapshot(const Ids &, double, double, PdPolicy,
                                    double, const Kernel *) const;

public:
  const uint64_t &verified_bytes;
  const PedigreeOperator &ped;
  const FeatureFile &g, &o;
  CacheIO &io;
  bool streaming = false, resident = false;
  explicit Cache(const fs::path &, double cap);
  const string &coverage;
  BCalibration calibration = BCalibration::legacy;
  const fs::path &raw_fpkm;
  const string &raw_hash;
  Kernel training_omics(const Ids &, double);
  const string &mode() const { return coverage; }
  Layers materialize(double cap);
  PopulationKernel prepare(const Ids &population, double a, double b,
                           PdPolicy policy, double cap,
                           const Kernel *available_omics = nullptr);
};
void prepare_cache(const fs::path &ped, const fs::path &snp,
                   const fs::path &omics, bool fpkm, const fs::path &dir,
                   double cap, bool two_bit = false,
                   GrmMethod method = GrmMethod::legacy,
                   size_t parent_cache_slots = 8192);
void scan_genotypes(
    const fs::path &, const std::function<void(const Ids &)> &,
    const std::function<void(const string &, const std::vector<uint8_t> &)> &);
void scan_table(const fs::path &,
                const std::function<void(const Ids &)> &header,
                const std::function<void(const Ids &)> &row);
} // namespace fsb
