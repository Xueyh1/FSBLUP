#include "likelihood.hpp"
#include "linear.hpp"
#include "review_cache.hpp"
#include "variance_failure.hpp"
#include <cstdint>
namespace fsb {
namespace {
uint64_t mix(uint64_t x) {
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}
using Rule = LanczosRule;
struct ProbeSet {
  const TrainKernel &k;
  const FitOptions &o;
  FitAudit &audit;
  std::vector<uint64_t> keys;
  using Pair = std::pair<Rule, Rule>;
  std::vector<Pair> rules;
  std::optional<Pair> design_rule, response_rule;
  double traceK, tail_mean = 0;
  std::unique_ptr<System> system;
  std::unique_ptr<Projection> projection;
  vec response, quad, rank_term;
  mat info, solved_samples;
  double offset_term = 0;
  mat directions;
  vec anchors;
  std::vector<vec> energy_deviation;
  ProbeSet(const TrainKernel &kernel, const FitOptions &options, FitAudit &a)
      : k(kernel), o(options), audit(a) {
    if (o.cv_checkpoint && !o.read_cv_checkpoint)
      rules.reserve(o.probes);
    traceK = arma::accu(k.diagonal);
    for (auto &key : k.ids) {
      uint64_t h = 14695981039346656037ULL;
      for (unsigned char c : key)
        h = (h ^ c) * 1099511628211ULL;
      keys.push_back(h);
    }
    require(keys.size() == k.diagonal.n_elem, "missing stochastic probe IDs");
    const size_t rank = std::min(keys.size() - 1, size_t(o.trace_rank));
    if (rank) {
      mat sketch(keys.size(), rank);
      // Independent pilot domain. Conditional on this basis, each subsequent
      // Rademacher quadratic minus the known trace has expectation zero.
      for (size_t j = 0; j < rank; ++j)
        sketch.col(j) = probe((uint64_t(1) << 40) + j);
      mat q, r;
      require(arma::qr_econ(q, r, k.apply(sketch)), "trace control QR failed");
      mat small = q.t() * k.apply(q), rot;
      audit.matvec += 2 * rank;
      require(arma::eig_sym(anchors, rot, .5 * small + .5 * small.t()),
              "trace control eigensolve failed");
      anchors = arma::clamp(anchors, 0., arma::datum::inf);
      directions = q * rot;
      tail_mean =
          std::max(0., (traceK - arma::accu(anchors)) / (keys.size() - rank));
    }
    if (o.cv_checkpoint) {
      const auto &saved = *o.cv_checkpoint;
      audit.checkpoint_key = saved.fingerprint;
      if (o.read_cv_checkpoint && saved.rules.size() % o.slq_batch == 0) {
        rules = saved.rules;
        design_rule = saved.design;
        response_rule = saved.response;
        if (!anchors.empty())
          for (size_t j = 0; j < rules.size(); ++j)
            energy_deviation.push_back(arma::square(directions.t() * probe(j)) -
                                       1);
        audit.probes = audit.reused_probes = rules.size();
        audit.reused_slq_matvec = saved.slq_matvec;
      }
    }
  }
  ~ProbeSet() {
    // Coarse writers and review readers belong to disjoint phases. There is
    // one task per weight and each fold evaluation is synchronous.
    if (o.cv_checkpoint && !o.read_cv_checkpoint) {
      auto &saved = *o.cv_checkpoint;
      saved.rules = std::move(rules);
      saved.design = std::move(design_rule);
      saved.response = std::move(response_rule);
      saved.slq_matvec = 0;
      for (const auto &pair : saved.rules)
        saved.slq_matvec += pair.second.nodes.n_elem;
      if (saved.design)
        saved.slq_matvec += saved.design->second.nodes.n_elem;
      if (saved.response)
        saved.slq_matvec += saved.response->second.nodes.n_elem;
    }
  }
  vec probe(size_t index) const {
    vec z(keys.size());
    auto tag = mix(uint64_t(o.seed) ^ mix(index));
    for (size_t i = 0; i < keys.size(); ++i)
      z[i] = (mix(keys[i] ^ tag) & 1) ? 1 : -1;
    return z;
  }
  Pair build(const vec &z, const vec *orthogonal_to = nullptr) {
    size_t depth =
        std::min<size_t>(z.n_elem - (orthogonal_to ? 1 : 0), 2 * o.slq_depth);
    bool full = o.full_reorth;
    mat basis;
    if (full)
      basis.set_size(z.n_elem, depth);
    double spectral_scale = 1;
    vec q = z / arma::norm(z), prev(z.n_elem, arma::fill::zeros), d(depth),
        b(depth);
    size_t used = 0;
    for (size_t j = 0; j < depth; ++j) {
      if (full)
        basis.col(j) = q;
      vec source = q;
      if (orthogonal_to)
        source -= *orthogonal_to * arma::dot(*orthogonal_to, source);
      vec v = k.apply(source);
      ++audit.slq_matvec;
      ++audit.matvec;
      if (orthogonal_to)
        v -= *orthogonal_to * arma::dot(*orthogonal_to, v);
      if (j)
        v -= b[j - 1] * prev;
      d[j] = arma::dot(q, v);
      v -= d[j] * q;
      if (full) {
        auto columns = basis.head_cols(j + 1);
        for (int pass = 0; pass < 2; ++pass)
          v -= columns * (columns.t() * v);
      } else {
        v -= q * arma::dot(q, v);
        if (j)
          v -= prev * arma::dot(prev, v);
      }
      if (orthogonal_to)
        v -= *orthogonal_to * arma::dot(*orthogonal_to, v);
      b[j] = arma::norm(v);
      used = j + 1;
      spectral_scale = std::max(spectral_scale, std::abs(d[j]) + b[j]);
      if (b[j] <= std::sqrt(arma::datum::eps) * spectral_scale || used == depth)
        break;
      prev = std::move(q);
      q = v / b[j];
    }
    return quadrature(d, b, used, arma::dot(z, z), orthogonal_to != nullptr);
  }
  Pair quadrature(const vec &d, const vec &b, size_t used, double norm_squared,
                  bool contrast) {
    auto rule = [&](size_t m) {
      mat t = arma::diagmat(d.head(m));
      if (m > 1) {
        t.diag(1) = b.head(m - 1);
        t.diag(-1) = b.head(m - 1);
      }
      Rule r;
      mat v;
      require(arma::eig_sym(r.nodes, v, t),
              "SLQ tridiagonal eigensolve failed");
      if (r.nodes.min() < -1e-10 * std::max(1., r.nodes.max()))
        throw std::runtime_error(
            "SLQ negative Ritz spectrum min=" + std::to_string(r.nodes.min()) +
            " max=" + std::to_string(r.nodes.max()) + " depth=" +
            std::to_string(m) + " contrast=" + std::to_string(contrast));
      r.nodes = arma::clamp(r.nodes, 0., arma::datum::inf);
      r.weights = norm_squared * arma::square(v.row(0).t());
      return r;
    };
    return {rule(std::min(used, o.slq_depth)), rule(used)};
  }
  void build_panel(size_t width) {
    // Separate scalar Lanczos recurrences share a streamed matmat, not a
    // block-Krylov space. Deflate each column independently on breakdown.
    const size_t n = keys.size(), depth = std::min(n, 2 * o.slq_depth);
    mat q(n, width), prev(n, width, arma::fill::zeros), d(depth, width),
        b(depth, width);
    uvec active = arma::regspace<uvec>(0, width - 1), length(width);
    vec scale(width, arma::fill::ones);
    for (size_t c = 0; c < width; ++c) {
      auto z = probe(rules.size() + c);
      if (!anchors.empty())
        energy_deviation.push_back(arma::square(directions.t() * z) - 1);
      q.col(c) = z / std::sqrt(double(n));
    }
    for (size_t j = 0; j < depth && !active.empty(); ++j) {
      mat v = k.apply(q.cols(active));
      audit.matvec += active.n_elem;
      audit.slq_matvec += active.n_elem;
      std::vector<arma::uword> next;
      for (size_t h = 0; h < active.n_elem; ++h) {
        auto c = active[h];
        auto col = v.col(h);
        if (j)
          col -= b(j - 1, c) * prev.col(c);
        d(j, c) = arma::dot(q.col(c), col);
        col -= d(j, c) * q.col(c);
        col -= arma::dot(q.col(c), col) * q.col(c);
        if (j)
          col -= arma::dot(prev.col(c), col) * prev.col(c);
        b(j, c) = arma::norm(col);
        length[c] = j + 1;
        scale[c] = std::max(scale[c], std::abs(d(j, c)) + b(j, c));
        if (j + 1 < depth && b(j, c) > std::sqrt(arma::datum::eps) * scale[c]) {
          prev.col(c) = q.col(c);
          q.col(c) = col / b(j, c);
          next.push_back(c);
        }
      }
      active = uvec(next);
    }
    for (size_t c = 0; c < width; ++c)
      rules.push_back(quadrature(d.col(c), b.col(c), length[c], n, false));
  }
  void ensure(size_t count) {
    while (rules.size() < count) {
      if (o.slq_batch > 1) {
        build_panel(std::min(count - rules.size(), o.slq_batch));
        audit.probes = rules.size();
        continue;
      }
      vec z = probe(rules.size());
      rules.push_back(build(z));
      audit.probes = rules.size();
      if (!anchors.empty())
        energy_deviation.push_back(arma::square(directions.t() * z) - 1);
    }
  }
  mat controls(double g, double e, size_t count) const {
    mat out(3, count, arma::fill::zeros);
    if (anchors.empty() && keys.size() > 512)
      return out;
    double mean = traceK / keys.size(), den = g * mean + e;
    mat f(3, anchors.n_elem);
    if (!anchors.empty()) {
      vec d = g * anchors + e;
      double tail = g * tail_mean + e;
      f.row(0) = (arma::log(d) - std::log(tail)).t();
      f.row(1) = (anchors / d - tail_mean / tail).t();
      f.row(2) = (1 / d - 1 / tail).t();
    }
    for (size_t j = 0; j < count; ++j) {
      double centered = rules[j].second.first() - traceK;
      if (!anchors.empty()) {
        out.col(j) = f * energy_deviation[j];
        centered -= arma::dot(anchors - tail_mean, energy_deviation[j]);
      }
      out(0, j) += g / den * centered;
      out(1, j) += e / (den * den) * centered;
      out(2, j) -= g / (den * den) * centered;
    }
    return out;
  }
};
struct State {
  vec score, lik;
  mat information, samples;
  double depth, ypy;
};
State evaluate(ProbeSet &probes, const mat &x, const vec &y, double g, double e,
               size_t count, bool score, bool verify = false) {
  if (probes.o.charge)
    probes.o.charge(0, 0);
  probes.ensure(count);
  auto &audit = probes.audit;
  ++audit.trials;
  State s;
  s.lik.set_size(count);
  s.depth = 0;
  double offset = 0;
  vec quadratic(2), rank_correction(2);
  System *sys = nullptr;
  if (probes.o.probe_lanczos && !verify && x.n_cols == 1) {
    // The Krylov space of K (or Q2'KQ2) is shift-invariant. Store scalar
    // quadrature measures for this design and response only, never across
    // folds.
    if (!probes.design_rule) {
      vec unit = x.col(0) / arma::norm(x.col(0));
      probes.design_rule = probes.build(x.col(0));
      probes.response_rule = probes.build(y - unit * arma::dot(unit, y), &unit);
    }
    auto data = [&](const Rule &xr, const Rule &yr) {
      vec xi = 1 / (g * xr.nodes + e), yi = 1 / (g * yr.nodes + e);
      return std::log(arma::dot(xr.weights, xi)) + arma::dot(yr.weights, yi);
    };
    const auto &xr = probes.design_rule->second,
               &yr = probes.response_rule->second;
    offset = data(xr, yr);
    s.ypy = arma::accu(yr.weights / (g * yr.nodes + e));
    s.depth = std::abs(offset - data(probes.design_rule->first,
                                     probes.response_rule->first)) /
              x.n_rows;
    if (score) {
      vec xi = 1 / (g * xr.nodes + e), yi = 1 / (g * yr.nodes + e);
      vec ww = xr.weights % arma::square(xi) / arma::dot(xr.weights, xi),
          rr = yr.weights % arma::square(yi);
      rank_correction = {arma::dot(ww, xr.nodes), arma::accu(ww)};
      quadratic = {arma::dot(rr, yr.nodes), arma::accu(rr)};
      if (probes.o.varcomp == "ai-reml") {
        vec power = rr % yi;
        double off = arma::dot(power, yr.nodes);
        s.information =
            .5 * mat{{arma::dot(power, arma::square(yr.nodes)), off},
                     {off, arma::accu(power)}};
      }
    }
  } else {
    if (!probes.system || probes.system->g != g || probes.system->e != e) {
      probes.projection.reset();
      probes.system = std::make_unique<System>(probes.k, g, e, probes.o, audit);
      probes.projection = std::make_unique<Projection>(*probes.system, x);
      probes.response = probes.projection->fit_response(y, "y").r;
      probes.offset_term =
          2 * arma::accu(arma::log(probes.projection->lower.diag())) +
          arma::dot(y, probes.response);
      probes.quad.reset();
      probes.solved_samples.reset();
    }
    sys = probes.system.get();
    auto &p = *probes.projection;
    const vec &r = probes.response;
    offset = probes.offset_term;
    s.ypy = arma::dot(y, probes.response);
    if (score && !probes.quad.empty()) {
      quadratic = probes.quad;
      rank_correction = probes.rank_term;
      s.information = probes.info;
    } else if (score) {
      vec kr = probes.k.apply(r);
      ++audit.matvec;
      mat dr = arma::join_rows(kr, r);
      quadratic = dr.t() * r;
      if (probes.o.varcomp == "ai-reml") {
        vec pg = p.apply_P(kr), pe = p.apply_P(r);
        s.information = .5 * dr.t() * arma::join_rows(pg, pe);
        s.information = .5 * s.information + .5 * s.information.t();
      }
      mat kw = probes.k.apply(p.w);
      audit.matvec += p.w.n_cols;
      mat invwx = arma::solve(arma::trimatl(p.lower), p.w.t(),
                              arma::solve_opts::no_approx),
          invkw = arma::solve(arma::trimatl(p.lower), kw.t(),
                              arma::solve_opts::no_approx);
      rank_correction = {arma::accu(invwx % invkw),
                         arma::accu(arma::square(invwx))};
      probes.quad = quadratic;
      probes.rank_term = rank_correction;
      probes.info = s.information;
    }
  }
  mat controls = probes.controls(g, e, count);
  double delta = 0;

  for (size_t j = 0; j < count; ++j) {
    auto &q = probes.rules[j];
    double fine = q.second.logdet(g, e);
    delta += fine - q.first.logdet(g, e);

    s.lik[j] = -.5 * (fine - controls(0, j) + offset);
  }
  s.depth = std::max(s.depth, std::abs(delta) / (count * x.n_rows));
  audit.depth_error = std::max(audit.depth_error, s.depth);
  if (score && !(s.depth <= probes.o.slq_tol))
    throw SlqDepthInsufficient(
        "stochastic precision insufficient: SLQ depth; increase --slq-depth");
  if (!score)
    return s;
  s.samples.set_size(2, count);
  if (probes.o.probe_lanczos && !verify) {
    for (size_t j = 0; j < count; ++j) {
      const auto &q = probes.rules[j].second;
      vec inv = 1 / (g * q.nodes + e);

      s.samples(0, j) = arma::dot(q.weights, q.nodes % inv) -
                        rank_correction[0] - controls(1, j);
      s.samples(1, j) =
          arma::dot(q.weights, inv) - rank_correction[1] - controls(2, j);
    }
  } else {
    size_t saved = std::min(count, size_t(probes.solved_samples.n_cols));
    if (saved)
      s.samples.head_cols(saved) = probes.solved_samples.head_cols(saved);
    for (size_t i = saved; i < count; i += probes.o.batch) {
      size_t width = std::min(count - i, probes.o.batch);
      mat z(x.n_rows, width);
      for (size_t j = 0; j < width; ++j)
        z.col(j) = probes.probe(i + j);
      mat h = solve_panel(*sys, z, "probe"), kz = probes.k.apply(z);
      audit.matvec += width;
      for (size_t j = 0; j < width; ++j) {
        // z' V^-1 D_i z minus tr(C^-1 W' D_i W) is Hutchinson on PD_i
        // with the stochastic fixed-effect term replaced by its exact mean.

        s.samples(0, i + j) = arma::dot(h.col(j), kz.col(j)) -
                              rank_correction[0] - controls(1, i + j);
        s.samples(1, i + j) = arma::dot(h.col(j), z.col(j)) -
                              rank_correction[1] - controls(2, i + j);
      }
    }
    probes.solved_samples = s.samples;
  }
  vec traces = arma::mean(s.samples, 1);
  audit.trace_identity_error =
      std::abs(g * traces[0] + e * traces[1] - (x.n_rows - x.n_cols));
  audit.logdet_se = 2 * arma::stddev(s.lik) / std::sqrt(double(count));
  s.score = .5 * (quadratic - traces);
  vec se = arma::stddev(s.samples, 0, 1) / std::sqrt(double(count));
  audit.trace_se_g = se[0];
  audit.trace_se_e = se[1];
  return s;
}
// Profile the common covariance scale analytically at each variance ratio.
// The same ordered probes supply both likelihoods, including control variates.
struct FaceCheck {
  double g = 0, e = 0, gain = -INFINITY;
  bool unresolved = false;
};
FaceCheck compare_candidates(ProbeSet &p, const mat &x, const vec &y,
                             const vec &face_lik, double scale, double km,
                             size_t count, int it, double design_logdet,
                             double face_depth = 0, double incumbent_ratio = 0,
                             bool checked_face = false) {
  auto started = std::chrono::steady_clock::now();
  FaceCheck best;
  double df = x.n_rows - x.n_cols;
  struct Sample {
    double ratio, g, e, gain, error, depth;
  };
  std::vector<Sample> samples;
  const bool screen = p.o.likelihood_screen && p.o.probe_lanczos &&
                      checked_face && x.n_cols == 1 && x.n_rows > 64;
  auto evaluate_ratio = [&](double ratio, bool verify,
                            const char *label) -> Sample {
    double g = scale / (km + ratio), e = ratio * g;
    auto before = p.audit.matvec, rhs_before = p.audit.rhs;
    auto state = evaluate(p, x, y, g, e, count, false, verify);
    double factor = state.ypy / df;
    require(factor > 0 && std::isfinite(factor),
            "invalid profiled stochastic scale");
    g *= factor;
    e *= factor;
    vec lik = state.lik +
              .5 * (design_logdet + state.ypy - df - df * std::log(factor));
    auto diff =
        paired_likelihood(lik, face_lik, (state.depth + face_depth) * x.n_rows);
    auto &step = p.audit.steps.emplace_back(
        Iteration{it, 0, g, e, arma::mean(lik), NAN, NAN, 0, 0, label, count,
                  diff.standard_error, state.depth});
    step.face_gain = diff.gain;
    step.face_matvec = p.audit.matvec - before;
    step.comparison_rhs = p.audit.rhs - rhs_before;
    return {ratio, g, e, diff.gain, diff.margin, state.depth};
  };
  auto sample = [&](double ratio) {
    samples.push_back(evaluate_ratio(ratio, !incumbent_ratio && !screen,
                                     screen            ? "lanczos-face-screen"
                                     : incumbent_ratio ? "interior-challenger"
                                                       : "face-challenger"));
  };
  for (int j = -8; j <= 8; ++j)
    sample(std::exp2(j * 1.5) * km);
  if (x.n_rows > 64) {
    // Ritz nodes inform the range but cannot certify a zero eigenvalue.
    // Extend in powers of four on poorly covered scales and bisect sampled
    // basins. Paired sampling, depth and checked-solve tests still govern
    // adoption.
    double low = km, high = km;
    for (const auto &rule : p.rules) {
      low = std::min(low, rule.second.nodes.min());
      high = std::max(high, rule.second.nodes.max());
    }
    low = std::max(km * 1e-10, low / 4);
    high = std::max(high * 4, km);
    for (int side : {-1, 1}) {
      double t = km * std::exp2(side * 12.);
      for (int j = 0; side < 0 ? t > low : t < high; ++j) {
        if (j == 14) {
          best.unresolved = true;
          break;
        }
        t *= side < 0 ? .25 : 4.;
        sample(t);
      }
    }
    auto by_ratio = [](const Sample &a, const Sample &b) {
      return a.ratio < b.ratio;
    };
    std::sort(samples.begin(), samples.end(), by_ratio);
    const auto coarse = samples;
    size_t refined = 0;
    for (size_t i = 1; i + 1 < coarse.size(); ++i) {
      const auto &v = coarse[i];
      if (v.gain <= coarse[i - 1].gain || v.gain <= coarse[i + 1].gain ||
          v.gain + v.error < 0)
        continue;
      if (incumbent_ratio >= coarse[i - 1].ratio &&
          incumbent_ratio <= coarse[i + 1].ratio)
        continue;
      if (refined++ == 4) {
        best.unresolved = true;
        break;
      }
      sample(std::sqrt(coarse[i - 1].ratio) * std::sqrt(v.ratio));
      sample(std::sqrt(coarse[i + 1].ratio) * std::sqrt(v.ratio));
    }
    // An outward-rising edge beyond the explored spectral window needs
    // more evidence before it can support acceptance of an interior mode.
    if (incumbent_ratio &&
        ((coarse.front().gain + coarse.front().error >= 0 &&
          coarse.front().gain > coarse[1].gain + coarse.front().error) ||
         (coarse.back().gain + coarse.back().error >= 0 &&
          coarse.back().gain >
              coarse[coarse.size() - 2].gain + coarse.back().error)))
      best.unresolved = true;
  }
  // Insert the incumbent itself so a grid node in its basin is not
  // mistaken for an independent maximum when the paired SE is nonzero.
  if (incumbent_ratio) {
    samples.push_back({incumbent_ratio, 0, 0, 0, 0, 0});
    std::stable_sort(
        samples.begin(), samples.end(),
        [](const Sample &a, const Sample &b) { return a.ratio < b.ratio; });
  }
  if (screen) {
    std::stable_sort(samples.begin(), samples.end(),
                     [](const Sample &a, const Sample &b) {
                       // Keep upper-bound ordering strict even for an
                       // unresolved nonfinite screen.
                       auto upper = [](const Sample &s) {
                         double bound = s.gain + s.error;
                         return std::isnan(bound) ? arma::datum::inf : bound;
                       };
                       return upper(a) > upper(b);
                     });
  }
  size_t checked = 0;
  for (size_t i = 0; i < samples.size(); ++i) {
    auto v = samples[i];
    if (incumbent_ratio &&
        (v.g == 0 || (i && samples[i - 1].gain >= v.gain) ||
         (i + 1 < samples.size() && samples[i + 1].gain >= v.gain)))
      continue;
    if (screen) {
      if (std::isfinite(v.gain) && std::isfinite(v.error) &&
          v.depth <= p.o.slq_tol && v.gain + v.error < 0)
        continue;
      if (checked == 4) {
        best.unresolved = true;
        break;
      }
      ++checked;
      v = evaluate_ratio(v.ratio, true, "pcg-checked-face-screen");
      if (!std::isfinite(v.gain) || !std::isfinite(v.error)) {
        best.unresolved = true;
        continue;
      }
    }
    if (v.gain > v.error && v.depth <= p.o.slq_tol && v.gain > best.gain) {
      best.g = v.g;
      best.e = v.e;
      best.gain = v.gain;
    }
    if (v.gain + v.error >= 0 || (!incumbent_ratio && v.depth > p.o.slq_tol))
      best.unresolved = true;
  }
  p.audit.comparison_seconds +=
      std::chrono::duration<double>(std::chrono::steady_clock::now() - started)
          .count();
  return best;
}
// For a small complement it is cheaper to bracket competing basins on
// Q2'KQ2 once than to solve p systems at each trial ratio. Only a
// separated, superior peak needs a common-probe verification.
FaceCheck contrast_rival(ProbeSet &p, const mat &x, const vec &y, double km,
                         double g, double e, int it) {
  auto start = std::chrono::steady_clock::now();
  mat q, r, rotation;
  require(arma::qr(q, r, x), "contrast QR failed");
  mat basis = q.tail_cols(x.n_rows - x.n_cols);
  mat kernel = basis.t() * p.k.apply(basis);
  p.audit.matvec += basis.n_cols;
  vec eigen;
  require(arma::eig_sym(eigen, rotation, .5 * kernel + .5 * kernel.t()),
          "contrast screening eigensolve failed");
  vec energy = arma::square(rotation.t() * basis.t() * y);
  auto profile = [&](double ratio) {
    vec d = eigen + ratio;
    require(d.min() > 0, "nonpositive contrast covariance in comparison");
    double u = arma::mean(energy / d);
    return std::pair{
        u, -.5 * (eigen.n_elem * (1 + std::log(u)) + arma::accu(arma::log(d)))};
  };
  double center = e / g, base = profile(center).second;
  FaceCheck best;
  for (int side : {-1, 1}) {
    double valley = 0;
    for (int j = 1; j <= 16; ++j) {
      double ratio = center * std::exp2(side * j);
      auto [u, lik] = profile(ratio);
      double gain = lik - base;
      auto &step = p.audit.steps.emplace_back(Iteration{
          it, 0, u, u * ratio, lik, NAN, NAN, 0, 0, "contrast-challenger"});
      step.face_gain = gain;
      step.face_matvec = (side == -1 && j == 1) ? basis.n_cols : 0;
      double tol = 64 * arma::datum::eps * (1 + std::abs(base));
      if (valley < -tol && gain > tol && gain > best.gain) {
        best.g = u;
        best.e = u * ratio;
        best.gain = gain;
      }
      valley = std::min(valley, gain);
    }
  }
  p.audit.comparison_seconds +=
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
          .count();
  return best;
}
} // namespace
Estimates estimate_stochastic(const TrainKernel &k, const mat &x, const vec &y,
                              double g, double e, const FitOptions &o,
                              FitAudit &a) {
  ProbeSet probes(k, o, a);
  size_t count = o.probes, df = x.n_rows - x.n_cols;
  auto finish = [&](Estimates estimate) {
    if (o.record_logdet_samples && probes.rules.size() >= 2) {
      size_t n = probes.rules.size();
      mat controls = probes.controls(estimate.g, estimate.e, n);
      a.logdet_samples.set_size(n);
      for (size_t i = 0; i < n; ++i)
        a.logdet_samples[i] =
            probes.rules[i].second.logdet(estimate.g, estimate.e) -
            controls(0, i);
      // Re-evaluate at the adopted variances. The last scored Newton iterate
      // can differ from an accepted spectral optimum or variance boundary.
      if (a.logdet_samples.is_finite()) {
        a.logdet_samples -= arma::mean(a.logdet_samples);
        a.logdet_se = arma::stddev(a.logdet_samples) / std::sqrt(double(n));
      } else {
        a.logdet_samples.reset();
        a.logdet_se = NAN;
      }
    }
    return estimate;
  };
  vec ols = arma::solve(x, y, arma::solve_opts::no_approx);
  double scale = arma::dot(y - x * ols, y - x * ols) / df;
  double km = arma::mean(k.diagonal), floor = scale * 1e-9;
  vec units = {scale / km, scale};
  double design_logdet;
  double sign;
  arma::log_det(design_logdet, sign, x.t() * x);
  // At g=0 the inward score has an exact linear-time trace even in
  // stochastic mode. Avoid a multiplicative EM approach to zero forever.
  mat qx, rx;
  require(arma::qr_econ(qx, rx, x), "fixed design QR failed");
  vec residual = y - x * ols;
  mat kq = k.apply(qx);
  vec ky = k.apply(residual);
  a.matvec += qx.n_cols + 1;
  double zero_score = .5 * (arma::dot(residual, ky) / (scale * scale) -
                            (probes.traceK - arma::accu(qx % kq)) / scale);
  double zero_lik = -.5 * df * (std::log(scale) + 1);
  if (k.scalar_identity) {
    double part = scale / (1 + km);
    a.steps.push_back(
        {0, 0, part, part, zero_lik, 0, 0, 0, 0, "structural-scalar-identity"});
    return {part, part, zero_lik, "unidentifiable;lambda=1"};
  }
  // The identifiable kernel is the compression to the orthogonal
  // complement of X. The trace supplies its only possible scalar value.
  double scalar = (probes.traceK - arma::accu(qx % kq)) / df;
  auto deviation = [&](const vec &v, const vec &kv) -> vec {
    vec projected = kv - kq * (qx.t() * v) - scalar * v;
    return projected - qx * (qx.t() * projected);
  };
  double tol = 1e-12 * std::max(1., std::abs(scalar));
  if (arma::norm(deviation(residual, ky)) <= tol * arma::norm(residual)) {
    double squared = 0;
    size_t width = x.n_rows <= 64 ? x.n_rows : 4;
    for (size_t i = 0; i < width && squared <= tol * tol; ++i) {
      vec v(x.n_rows, arma::fill::zeros);
      if (x.n_rows <= 64)
        v[i] = 1;
      else
        v = probes.probe(i) / std::sqrt(double(x.n_rows));
      vec diff = deviation(v, k.apply(v));
      ++a.matvec;
      squared += arma::dot(diff, diff);
    }
    if (squared <= tol * tol) {
      require(x.n_rows <= 64, "stochastic precision insufficient: contrast "
                              "kernel indistinguishable from scalar identity");
      double roundoff = 32 * arma::datum::eps * std::sqrt(double(x.n_rows)) *
                        std::max(1., km);
      require(squared <= roundoff * roundoff,
              "near-unidentifiable contrast kernel at numerical resolution");
      double part = scale / (1 + scalar);
      a.steps.push_back(
          {0, 0, part, part, zero_lik, 0, 0, 0, 0, "unidentifiable"});
      return {part, part, zero_lik, "unidentifiable;lambda=1"};
    }
  }
  // A small full-rank certificate permits an actual zero-residual face.
  // For larger operators compare a strictly positive ray instead. Never
  // infer nonsingularity from a collection of Ritz values.
  bool checked_spd = false, certified_spd = false;
  double endpoint_g = 0;
  std::optional<Estimates> spectral_winner;
  std::optional<Contrast> spectrum;
  auto residual_candidate = [&](const vec &incumbent,
                                int iteration) -> std::optional<Estimates> {
    if (!checked_spd && x.n_rows <= 64) {
      auto tick = std::chrono::steady_clock::now();
      mat dense(x.n_rows, x.n_rows);
      for (size_t j = 0; j < x.n_rows; ++j) {
        vec unit(x.n_rows, arma::fill::zeros);
        unit[j] = 1;
        dense.col(j) = k.apply(unit);
        ++a.matvec;
      }
      mat l;
      certified_spd = arma::chol(l, dense) &&
                      arma::rcond(l) > std::sqrt(x.n_rows * arma::datum::eps);
      if (certified_spd) {
        Contrast c;
        residual_spectrum(dense, x, y, c.eigen, c.z);
        certified_spd = c.eigen.min() > 0;
        if (certified_spd) {
          spectral_winner = spectral_profile(c, a);
          auto &v = *spectral_winner;
          a.steps.push_back({iteration, 0, v.g, v.e, v.lik, NAN, NAN, 0, 0,
                             "exact-spectrum-best-" + v.status});
          a.steps.back().face_matvec = x.n_rows;
          endpoint_g = arma::mean(arma::square(c.z) / c.eigen);
          auto face = reml_derivatives(c, endpoint_g, 0);
          if (face.score[1] * scale / df > o.score_tol)
            endpoint_g = 0;
          spectrum = std::move(c);
        }
      }
      a.comparison_seconds +=
          std::chrono::duration<double>(std::chrono::steady_clock::now() - tick)
              .count();
      checked_spd = true;
    }
    if (checked_spd && (!certified_spd || endpoint_g == 0))
      return std::nullopt;
    double rg = certified_spd ? endpoint_g : scale / km,
           re = certified_spd ? 0 : floor;
    auto before = a.matvec;
    auto st = evaluate(probes, x, y, rg, re, count, false, true);
    double factor = st.ypy / df;
    rg *= factor;
    re *= factor;
    vec ell =
        st.lik + .5 * (design_logdet + st.ypy - df - df * std::log(factor));
    vec diff = ell - incumbent;
    double gain = arma::mean(diff),
           se = arma::stddev(diff) / std::sqrt(double(count));
    require(ell.is_finite(),
            "stochastic precision insufficient: residual endpoint likelihood");
    auto &step = a.steps.emplace_back(Iteration{
        iteration, 0, rg, re, arma::mean(ell), NAN, NAN, 0, 0,
        certified_spd ? "residual-endpoint-check" : "positive-floor-check",
        count, se, st.depth});
    step.face_gain = gain;
    step.face_matvec = a.matvec - before;
    double error = 3.5 * se + st.depth * x.n_rows +
                   64 * arma::datum::eps * (1 + std::abs(arma::mean(ell)));
    if (gain < -error)
      return std::nullopt;
    if (gain <= error || st.depth > o.slq_tol)
      throw ProbeExhausted(
          "stochastic precision insufficient: competing variance boundaries");
    if (!certified_spd) {
      auto nearer = evaluate(probes, x, y, rg, .5 * re, count, false, true);
      vec change = nearer.lik + .5 * design_logdet - ell;
      double drift = arma::mean(change),
             drift_se = arma::stddev(change) / std::sqrt(double(count));
      a.steps.push_back({iteration, 0, rg, .5 * re,
                         arma::mean(nearer.lik) + .5 * design_logdet, NAN, NAN,
                         0, 0, "positive-floor-sensitivity", count, drift_se,
                         nearer.depth});
      a.steps.back().face_gain = drift;
      if (!change.is_finite() ||
          std::abs(drift) + 3.5 * drift_se +
                  (nearer.depth + st.depth) * x.n_rows >
              o.slq_tol * x.n_rows +
                  o.score_tol * (1 + std::abs(arma::mean(ell))))
        throw ProbeExhausted("stochastic precision insufficient: positive "
                             "residual floor sensitivity");
    }
    if (spectral_winner) {
      // This face has beaten the current iterate on paired, checked solves.
      // Compare it to the optimum over both charts on the SAME exact scale.
      return *spectral_winner;
    }
    // The feasible face still has to beat credible interior rays.
    auto interior =
        compare_candidates(probes, x, y, ell, scale, km, count, iteration,
                           design_logdet, st.depth, 0, true);
    if (std::isfinite(interior.gain))
      return Estimates{interior.g, interior.e, arma::mean(ell) + interior.gain,
                       "interior-restart"};
    if (interior.unresolved)
      throw ProbeExhausted(
          "stochastic precision insufficient: unresolved residual boundary");
    return Estimates{rg, re, arma::mean(ell),
                     certified_spd ? "residual-zero" : "approx-residual-floor"};
  };
  unsigned interior_restarts = 0;
  bool restarted = false;
  int it = 0;
  while (it <= o.max_reml) {
    a.updates = it;
    auto cur = evaluate(probes, x, y, g, e, count, true);
    double lik = arma::mean(cur.lik) + .5 * design_logdet;
    a.last_vu = std::scalbn(g, 2 * a.scale_exponent);
    a.last_ve = std::scalbn(e, 2 * a.scale_exponent);
    a.last_lik = lik - df * double(a.scale_exponent) * std::log(2.);
    vec scaled = cur.score % units / df;
    if (o.event && it % o.log_every == 0)
      o.event(a.context + " reml=" + std::to_string(it) +
              " probes=" + std::to_string(count));
    int info_rank =
        o.varcomp == "ai-reml" ? int(arma::rank(cur.information)) : -1;
    bool boundary_g = g == 0, boundary_e = e <= floor;
    vec se = .5 * vec{a.trace_se_g, a.trace_se_e} % units / df / 1.;
    const bool zero_kkt = zero_score * units[0] / df < -o.score_tol;
    // Multiplicative EM can approach a face very slowly from a nearly
    // zero initial component. Check a certified endpoint before that drift.
    if (it == 0 && !restarted && x.n_rows <= 64 &&
        (o.compare_interiors || std::min(km * g, e) < 1e-4 * (km * g + e))) {
      vec benchmark = cur.lik + .5 * design_logdet;
      if (zero_kkt && zero_lik > lik)
        benchmark.fill(zero_lik);
      try {
        if (auto winner = residual_candidate(benchmark, it)) {
          a.steps.push_back({it, 0, winner->g, winner->e, winner->lik, NAN, NAN,
                             0, 0, winner->status, count});
          if (winner->status != "interior-restart")
            return finish(*winner);
          g = winner->g;
          e = winner->e;
          restarted = true;
          continue;
        }
      } catch (const ProbeExhausted &) {
        if (count >= o.max_probes)
          throw;
        count = std::min(2 * count, o.max_probes);
        continue;
      }
    }
    if (zero_kkt && cur.score[0] < 0 && zero_lik >= lik && !restarted) {
      vec face_lik(count, arma::fill::value(zero_lik));
      try {
        if (auto winner = residual_candidate(face_lik, it)) {
          a.steps.push_back({it, 0, winner->g, winner->e, winner->lik, NAN, NAN,
                             0, 0, winner->status, count});
          if (winner->status != "interior-restart")
            return finish(*winner);
          g = winner->g;
          e = winner->e;
          restarted = true;
          continue;
        }
      } catch (const ProbeExhausted &) {
        if (count >= o.max_probes)
          throw;
        count = std::min(count * 2, o.max_probes);
        continue;
      }
      if (spectral_winner && spectral_winner->status == "interior" &&
          spectral_winner->lik > zero_lik + 1e-10) {
        g = spectral_winner->g;
        e = spectral_winner->e;
        restarted = true;
        a.steps.push_back({it, 0, g, e, spectral_winner->lik, NAN, NAN, 0, 0,
                           "interior-restart", count});
        continue;
      }
      auto best = compare_candidates(probes, x, y, face_lik, scale, km, count,
                                     it, design_logdet, 0, 0, true);
      if (std::isfinite(best.gain)) {
        a.steps.push_back({it, 0, best.g, best.e, zero_lik + best.gain, NAN,
                           NAN, 0, 0, "interior-restart", count});
        g = best.g;
        e = best.e;
        restarted = true;
        continue;
      }
      if (best.unresolved ||
          lik + 3.5 * arma::stddev(cur.lik) / std::sqrt(double(count)) +
                  cur.depth * x.n_rows >
              zero_lik) {
        if (count >= o.max_probes)
          throw ProbeExhausted(
              "stochastic precision insufficient: probe budget exhausted "
              "comparing boundary");
        count = std::min(2 * count, o.max_probes);
        continue;
      }
      a.steps.push_back({it, 0, 0, scale, zero_lik, zero_score, 0, 0, 0,
                         "genetic-zero", count});
      return finish({0, scale, zero_lik, "genetic-zero"});
    }
    bool converged = true;
    for (size_t j = 0; j < 2; ++j) {
      if ((j == 0 && boundary_g) || (j == 1 && boundary_e)) {
        converged &= scaled[j] + 1.96 * se[j] <= o.score_tol;
      } else
        converged &= std::abs(scaled[j]) <= o.score_tol;
    }
    auto more = [&] {
      a.steps.push_back({it, 0, g, e, lik, cur.score[0], cur.score[1], 0, 0,
                         "increase-probes", count, a.paired_se, cur.depth,
                         info_rank});
      if (count >= o.max_probes)
        throw ProbeExhausted(
            "stochastic precision insufficient: probe budget exhausted");
      count = std::min(2 * count, o.max_probes);
      a.logratio_se = 0;
    };
    double condition = 0;
    vec delta;
    if (o.varcomp == "ai-reml") {
      condition = arma::rcond(cur.information);
      if (condition <= 1e-14)
        throw std::runtime_error(
            "stochastic AI unidentifiable or ill-conditioned, rank=" +
            std::to_string(info_rank));
      delta =
          arma::solve(cur.information, cur.score, arma::solve_opts::no_approx);
      if (g > 0 && e > floor) {
        vec grad = arma::solve(cur.information, vec{-1 / g, 1 / e},
                               arma::solve_opts::no_approx);
        a.logratio_se = .5 *
                        arma::stddev(arma::conv_to<vec>::from(
                            (grad.t() * cur.samples).t())) /
                        std::sqrt(double(count));
      }
      if (g + delta[0] < 0 || e + delta[1] < floor) {
        vec dg = {
            -g, std::max(floor - e, (cur.score[1] + cur.information(1, 0) * g) /
                                        cur.information(1, 1))};
        vec de = {
            std::max(-g, (cur.score[0] - cur.information(0, 1) * (floor - e)) /
                             cur.information(0, 0)),
            floor - e};
        auto gain = [&](const vec &v) {
          return arma::dot(cur.score, v) -
                 .5 * arma::dot(v, cur.information * v);
        };
        delta = gain(dg) > gain(de) ? dg : de;
      }
    } else {
      delta = 2 * arma::square(vec{g, e}) % cur.score / x.n_rows;
      if (g + delta[0] < 0 || e + delta[1] <= 0) {
        more();
        continue;
      }
    }
    if (converged && !boundary_g && !boundary_e) {
      // Estimate the sensitivity of log(e/g) to Monte Carlo score noise using
      // the observed curvature in log-variance coordinates. EM needs no P(D_i
      // r).
      const double h = .001;
      auto f = [&](double u, double v) {
        auto s = evaluate(probes, x, y, g * std::exp(u), e * std::exp(v), count,
                          false);
        return arma::mean(s.lik);
      };
      double f0 = arma::mean(cur.lik);
      mat H(2, 2);
      H(0, 0) = (2 * f0 - f(h, 0) - f(-h, 0)) / (h * h);
      H(1, 1) = (2 * f0 - f(0, h) - f(0, -h)) / (h * h);
      H(1, 0) = H(0, 1) =
          -(f(h, h) - f(h, -h) - f(-h, h) + f(-h, -h)) / (4 * h * h);
      mat L;
      require(arma::chol(L, H),
              "stochastic precision insufficient: log-variance curvature");
      vec grad = arma::solve(H, vec{-1., 1.}, arma::solve_opts::no_approx);
      grad %= vec{g, e};
      a.logratio_se =
          .5 *
          arma::stddev(arma::conv_to<vec>::from((grad.t() * cur.samples).t())) /
          std::sqrt(double(count));
    }
    if (converged) {
      if (1.96 * se.max() > o.mc_tol ||
          (!boundary_g && !boundary_e && 1.96 * a.logratio_se > o.mc_tol)) {
        more();
        continue;
      }
      if (o.probe_lanczos) {
        auto certified = evaluate(probes, x, y, g, e, count, true, true);
        require(arma::abs((cur.score - certified.score) % units).max() / df <=
                    o.score_tol,
                "stochastic precision insufficient: SLQ derivative vs PCG; "
                "increase --slq-depth");
      }
      if (boundary_g || boundary_e ||
          (o.compare_interiors && zero_kkt && x.n_rows <= 64)) {
        vec competitor(count, arma::fill::value(zero_lik));
        if (!boundary_g && !boundary_e)
          competitor = cur.lik + .5 * design_logdet;
        try {
          if (auto winner = residual_candidate(competitor, it)) {
            if (winner->status != "interior-restart") {
              a.steps.push_back({it, 0, winner->g, winner->e, winner->lik, NAN,
                                 NAN, 0, 0, winner->status, count});
              return finish(*winner);
            }
            if (!restarted) {
              g = winner->g;
              e = winner->e;
              restarted = true;
              continue;
            }
          }
        } catch (const ProbeExhausted &) {
          more();
          continue;
        }
        if (boundary_e && zero_kkt && zero_lik > lik) {
          g = 0;
          e = scale;
          restarted = false;
          continue;
        }
      }
      if (o.compare_interiors && spectral_winner &&
          (boundary_g || boundary_e)) {
        const auto &v = *spectral_winner;
        a.steps.push_back({it, 0, v.g, v.e, v.lik, NAN, NAN, 0, 0,
                           "certified-boundary-comparison", count});
        return finish(v);
      }
      if (boundary_g || boundary_e) {
        auto best =
            compare_candidates(probes, x, y, cur.lik + .5 * design_logdet,
                               scale, km, count, it, design_logdet, cur.depth);
        if (std::isfinite(best.gain) && !restarted) {
          g = best.g;
          e = best.e;
          restarted = true;
          continue;
        }
        if (best.unresolved) {
          more();
          continue;
        }
      }
      if (o.compare_interiors && spectral_winner && !boundary_g &&
          !boundary_e) {
        // A convergence test is local even if the current pair is interior.
        // Once the full small spectrum is available, compare on that scale,
        // independent of the Monte Carlo log-determinant offset.
        auto tick = std::chrono::steady_clock::now();
        const auto &best = *spectral_winner;
        double here = reml_derivatives(*spectrum, g, e).lik;
        double gain = best.lik - here;
        bool adopt = gain > 2e-11 * (1 + std::abs(best.lik));
        a.steps.push_back(
            {it, 0, best.g, best.e, best.lik, NAN, NAN, 0, 0,
             adopt ? "adopt-spectrum-optimum" : "compared-exact-spectrum",
             count});
        a.steps.back().face_gain = gain;
        a.comparison_seconds += std::chrono::duration<double>(
                                    std::chrono::steady_clock::now() - tick)
                                    .count();
        if (adopt) {
          if (best.status != "interior")
            return finish(best);
          // Keep the public approximate-interior status for this stochastic
          // convergence path; the trace identifies the exact spectral adoption.
          return finish({best.g, best.e, best.lik, "approx-interior"});
        }
        return finish({g, e, lik, "approx-interior"});
      }
      if (o.compare_interiors && !boundary_g && !boundary_e) {
        bool compact =
            x.n_cols > 1 && x.n_rows <= 128 && df <= 32 && df < x.n_cols;
        auto rival =
            compact
                ? contrast_rival(probes, x, y, km, g, e, it)
                : compare_candidates(probes, x, y, cur.lik + .5 * design_logdet,
                                     scale, km, count, it, design_logdet,
                                     cur.depth, e / g);
        if (std::isfinite(rival.gain)) {
          if (o.probe_lanczos || compact) {
            auto tick = std::chrono::steady_clock::now();
            auto mv = a.matvec, rhs = a.rhs;
            auto incumbent = evaluate(probes, x, y, g, e, count, false, true);
            auto trial =
                evaluate(probes, x, y, rival.g, rival.e, count, false, true);
            vec difference = trial.lik - incumbent.lik;
            rival.gain = arma::mean(difference);
            double se = arma::stddev(difference) / std::sqrt(double(count));
            double uncertainty =
                3.5 * se + (trial.depth + incumbent.depth) * x.n_rows;
            auto &entry = a.steps.emplace_back(Iteration{
                it, 0, rival.g, rival.e,
                arma::mean(trial.lik) + .5 * design_logdet, NAN, NAN, 0, 0,
                "pcg-checked-challenger", count, se, trial.depth});
            entry.face_gain = rival.gain;
            entry.face_matvec = a.matvec - mv;
            entry.comparison_rhs = a.rhs - rhs;
            a.comparison_seconds += std::chrono::duration<double>(
                                        std::chrono::steady_clock::now() - tick)
                                        .count();
            if (rival.gain <= uncertainty) {
              more();
              continue;
            }
          }
          require(interior_restarts < 2, "stochastic precision insufficient: "
                                         "interior restart budget exhausted");
          ++interior_restarts;
          a.steps.push_back({it, 0, rival.g, rival.e, lik + rival.gain, NAN,
                             NAN, 0, 0, "higher-interior-restart", count});
          g = rival.g;
          e = rival.e;
          continue;
        }
        if (rival.unresolved) {
          more();
          continue;
        }
        a.steps.push_back({it, 0, g, e, lik, cur.score[0], cur.score[1], 0, 0,
                           "compared-interiors", count});
      }
      string status = boundary_g ? "approx-genetic-zero"
                      : boundary_e
                          ? "approx-residual-floor"
                          : (o.compare_interiors ? "approx-interior"
                                                 : "approx-interior-local");
      a.steps.push_back({it, 0, g, e, lik, cur.score[0], cur.score[1], 0,
                         condition, status, count, a.paired_se, cur.depth,
                         info_rank});
      return finish({g, e, lik, status});
    }
    if (it >= o.max_reml)
      throw RemlIterationLimit("stochastic REML iteration-limit");
    double step = 1;
    bool resample = false;
    int bt = 0;
    for (; bt <= o.max_backtracks; ++bt, step *= .5) {
      double ng = std::max(0., g + step * delta[0]),
             ne = std::max(floor, e + step * delta[1]);
      if (!std::isfinite(ng + ne))
        continue;
      auto trial = evaluate(probes, x, y, ng, ne, count, false);
      if (trial.depth > o.slq_tol)
        continue;
      vec diff = trial.lik - cur.lik;
      double gain = arma::mean(diff);
      a.paired_se = arma::stddev(diff) / std::sqrt(double(count));
      if (gain >= -1e-12 * (1 + std::abs(lik))) {
        if (gain < 1.96 * a.paired_se &&
            (1.96 * se.max() > o.mc_tol ||
             (g > 0 && e > floor && 1.96 * a.logratio_se > o.mc_tol))) {
          more();
          resample = true;
          break;
        }
        if (it % o.record_every == 0)
          a.steps.push_back({it, bt, g, e, lik, cur.score[0], cur.score[1],
                             step, condition,
                             bt ? "approx-damped-update" : "approx-update",
                             count, a.paired_se, cur.depth, info_rank});
        g = ng;
        e = ne;
        ++it;
        break;
      }
    }
    if (resample)
      continue;
    require(bt <= o.max_backtracks, "stochastic backtracking failed");
  }
  throw RemlIterationLimit("stochastic REML iteration-limit");
}
} // namespace fsb
