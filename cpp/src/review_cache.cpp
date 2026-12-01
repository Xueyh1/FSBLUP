#include "review_cache.hpp"
#include <fstream>
#include <iomanip>
#include <openssl/evp.h>
#include <sstream>
namespace fsb {
namespace {
class Digest {
  std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)> ctx{EVP_MD_CTX_new(),
                                                              EVP_MD_CTX_free};

public:
  Digest() {
    require(ctx && EVP_DigestInit_ex(ctx.get(), EVP_sha256(), nullptr) == 1,
            "review key setup failed");
  }
  void bytes(const void *data, size_t n) {
    require(EVP_DigestUpdate(ctx.get(), &n, sizeof(n)) == 1 &&
                (!n || EVP_DigestUpdate(ctx.get(), data, n) == 1),
            "review key update failed");
  }
  template <class T> void scalar(const T &x) { bytes(&x, sizeof(x)); }
  void text(const string &s) { bytes(s.data(), s.size()); }
  void names(const Ids &ids) {
    scalar(ids.size());
    for (const auto &id : ids)
      text(id);
  }
  void matrix(const mat &m) {
    scalar(m.n_rows);
    scalar(m.n_cols);
    bytes(m.memptr(), sizeof(double) * m.n_elem);
  }
  void kernel(const Kernel &k) {
    names(k.ids);
    matrix(k.values);
  }
  void options(const FitOptions &o) {
    for (const string *s : {&o.solver, &o.varcomp, &o.trace, &o.preconditioner})
      text(*s);
    for (double v : {o.rtol, o.atol, o.score_tol, o.initial_g, o.initial_e,
                     o.mc_tol, o.slq_tol, o.lambda})
      scalar(v);
    for (int v :
         {o.rank, o.trace_rank, o.max_pcg, o.max_reml, o.max_backtracks})
      scalar(v);
    for (size_t v : {o.probes, o.max_probes, o.slq_depth, o.slq_batch, o.batch,
                     o.design_panel})
      scalar(v);
    for (bool v : {o.full_reorth, o.probe_lanczos, o.likelihood_screen,
                   o.compare_interiors})
      scalar(v);
    scalar(o.seed);
  }
  string finish() {
    unsigned char raw[EVP_MAX_MD_SIZE];
    unsigned size = 0;
    require(EVP_DigestFinal_ex(ctx.get(), raw, &size) == 1,
            "review key finalization failed");
    std::ostringstream out;
    out << std::hex << std::setfill('0');
    for (unsigned i = 0; i < size; ++i)
      out << std::setw(2) << unsigned(raw[i]);
    return out.str();
  }
};
} // namespace
ReviewCache::ReviewCache(const Layers &layers, const Ids &refs, const mat &x,
                         const vec &y, const vec &truth,
                         const std::vector<Fold> &folds,
                         const std::map<std::pair<int, int>, Kernel> &masked,
                         const fs::path &manifest, const string &availability,
                         PdPolicy policy, const FitOptions &coarse,
                         const FitOptions &fine) {
  Digest h;
  h.text("FSBLUP 0.4.7 CV Lanczos rule v1");
  h.scalar(layers.calibration);
  h.scalar(policy);
  h.text(availability);
  h.options(coarse);
  h.options(fine);
  if (!manifest.empty()) {
    std::ifstream in(manifest, std::ios::binary);
    require(bool(in), "missing verified cache manifest");
    std::ostringstream content;
    content << in.rdbuf();
    require(!in.bad(), "review manifest read failed");
    h.text(content.str()); // includes hashes of the normalized feature streams
                           // and source policy
  } else {
    for (const auto *k : {&layers.a, &layers.g, &layers.o})
      h.kernel(*k);
  }
  h.names(refs);
  h.matrix(x);
  h.matrix(y);
  h.matrix(truth);
  const auto scope = h.finish();
  for (const auto &f : folds) {
    Digest key;
    key.text(scope);
    for (const auto *v : {&f.train, &f.valid}) {
      key.scalar(v->n_elem);
      for (auto i : *v)
        key.text(refs.at(i));
    }
    auto label = std::make_pair(f.repeat, f.fold);
    auto it = masked.find(label);
    if (it != masked.end())
      key.kernel(it->second);
    folds_.emplace(label, key.finish());
  }
}
double ReviewCache::maximum_bytes(size_t candidates, size_t folds,
                                  const FitOptions &o) {
  return double(candidates) * folds *
         (2048. +
          (double(o.probes) + 2.) * (sizeof(RulePair) + 48. * o.slq_depth));
}
std::shared_ptr<ProbeCheckpoint> ReviewCache::slot(double a, double b,
                                                   const Fold &f) {
  const auto &fold = folds_.at({f.repeat, f.fold});
  std::lock_guard<std::mutex> lock(mutex_);
  auto [it, inserted] = entries_.try_emplace({a, b, fold}, nullptr);
  if (inserted) {
    Digest key;
    key.text(fold);
    key.scalar(a);
    key.scalar(b);
    it->second = std::make_shared<ProbeCheckpoint>();
    it->second->fingerprint = key.finish();
  }
  return it->second;
}
} // namespace fsb
