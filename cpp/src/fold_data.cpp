#include "workflow.hpp"
namespace fsb {
namespace {
Ids names(const Options &opt, string key) {
  Ids cols;
  if (opt.has(key)) {
    std::istringstream ss(opt.get(key));
    string s;
    while (std::getline(ss, s, ','))
      cols.push_back(s);
    require(!cols.empty(), "empty column list");
    unique_ids(cols);
  }
  return cols;
}
Labels labels_from_file(const fs::path &path, const Ids &ids, bool &temporal) {
  auto t = read_table(path);
  size_t id = t.col("id"), r = t.col("repeat"), f = t.col("fold");
  std::map<string, size_t> idx;
  for (size_t i = 0; i < ids.size(); ++i)
    idx[ids[i]] = i;
  Labels labels;
  for (auto &row : t.rows) {
    int rep = integer(row[r], 1), fold = integer(row[f], 0);
    auto &v = labels[rep];
    if (v.empty())
      v.resize(ids.size(), -1);
    require(idx.count(row[id]), "fold ID outside reference: " + row[id]);
    auto i = idx.at(row[id]);
    require(v[i] == -1, "duplicate fold entry: " + row[id]);
    v[i] = fold;
    if (!fold)
      temporal = true;
  }
  for (auto &[r, v] : labels)
    require(std::find(v.begin(), v.end(), -1) == v.end(),
            "missing reference in folds file");
  return labels;
}
Ids fold_ids(const Ids &refs, const uvec &rows) {
  Ids ids;
  ids.reserve(rows.n_elem);
  for (auto i : rows)
    ids.push_back(refs[i]);
  return ids;
}
} // namespace
Phenotype phenotype(const Options &opt, const Table &t, double cap) {
  Phenotype p;
  p.ids = t.column(opt.get("id", "ID"));
  unique_ids(p.ids);
  size_t n = p.ids.size(), trait = t.col(opt.get("trait"));
  p.y.set_size(n);
  p.truth.set_size(n);
  for (size_t i = 0; i < n; ++i) {
    auto &r = t.rows[i];
    p.y[i] = missing(r[trait]) ? NAN : number(r[trait]);
    p.truth[i] = NAN;
  }
  p.ref = arma::find_finite(p.y);
  require(!p.ref.empty(), "no reference phenotypes");
  p.effects = {"(Intercept)"};
  auto covariates = names(opt, "covar");
  std::vector<std::pair<size_t, string>> indicators;
  for (auto &name : covariates) {
    t.col(name);
    p.effects.push_back(name);
  }
  for (auto &name : names(opt, "factor")) {
    auto values = t.column(name);
    std::set<string> levels(values.begin(), values.end());
    require(!levels.empty() && !missing(*levels.begin()) && !levels.count("NA"),
            "missing factor: " + name);
    p.levels.push_back(name + "=" + *levels.begin());
    size_t column = t.col(name);
    for (auto it = std::next(levels.begin()); it != levels.end(); ++it) {
      indicators.emplace_back(column, *it);
      p.effects.push_back(name + "=" + *it);
    }
  }
  require(p.ref.n_elem > p.effects.size(),
          "training design rank deficient or no residual degrees of freedom");
  require(double(n) * p.effects.size() * 16. / 1048576. < cap,
          "fixed design exceeds --memory-mb");
  p.x.ones(n, p.effects.size());
  size_t column = 1;
  for (auto &name : covariates) {
    auto source = t.col(name);
    for (size_t i = 0; i < n; ++i)
      p.x(i, column) = number(t.rows[i][source]);
    ++column;
  }
  for (auto &[source, level] : indicators) {
    for (size_t i = 0; i < n; ++i)
      p.x(i, column) = t.rows[i][source] == level;
    ++column;
  }
  unique_ids(p.effects);
  return p;
}
FoldDataPolicy fold_data(const Options &opt, const Table &t, const Phenotype &p,
                         const Layers &layers, const Ids &refs,
                         const fs::path &dir, double cap, Cache *source,
                         const string &availability) {
  const bool mask = availability == "mask-validation-omics";
  string metric = opt.get("metric", "cor");
  bool time = false;
  Labels labels;
  if (opt.has("folds-file"))
    labels = labels_from_file(opt.get("folds-file"), refs, time);
  else if (opt.has("year") || opt.has("ngen")) {
    time = true;
    string key = opt.has("year") ? "year" : "ngen";
    auto col = t.column(key);
    double cutoff = number(opt.get(key));
    for (auto i : p.ref)
      labels[1].push_back(number(col[i]) > cutoff);
  } else
    labels = random_labels(refs, integer(opt.get("folds", "5"), 2),
                           integer(opt.get("repeats", "2"), 1),
                           integer(opt.get("seed", "42"), 0));
  write_file(dir / "folds.tsv", [&](std::ostream &table) {
    table << "repeat\tfold\tid\n";
    for (auto &[r, v] : labels)
      for (size_t i = 0; i < refs.size(); ++i)
        table << r << '\t' << v[i] << '\t' << field(refs[i]) << '\n';
  });
  vec truth = p.truth.elem(p.ref);
  size_t column = t.col(opt.get("score-col", opt.get("trait")));
  for (size_t i = 0; i < truth.n_elem; ++i) {
    bool used = !time ||
                std::any_of(labels.begin(), labels.end(), [&](const auto &rep) {
                  return rep.second[i] == 1;
                });
    auto &raw = t.rows[p.ref[i]][column];
    if (used && !missing(raw))
      truth[i] = number(raw);
  }
  auto folds = split(labels, time, truth, metric, &refs);
  std::map<FoldKey, Kernel> observed;
  if (mask) {
    double retained = 0;
    for (const auto &f : folds) {
      if (!f.reason.empty())
        continue;
      auto ids = intersect(layers.o.ids, fold_ids(refs, f.train));
      require(!ids.empty() && ids.size() < layers.a.ids.size(),
              "masked mode B requires assayed training IDs and a "
              "prediction group");
      auto k = source ? source->training_omics(ids, cap - retained)
                      : layers.o.subset(ids);
      retained += 8. * k.values.n_elem / 1048576.;
      require(retained < cap, "masked fold kernels exceed --memory-mb");
      observed.emplace(FoldKey{f.repeat, f.fold}, std::move(k));
    }
    cap -= retained;
  }
  write_file(dir / "fold_counts.tsv", [&](std::ostream &summary) {
    summary
        << "repeat\tfold\ttraining\tvalidation\treason\tmissing_"
           "scores\tscorable_records\ttrain_A\ttrain_G\ttrain_O\tvalidation_"
           "A\tvalidation_G\tvalidation_O\tomics_availability\n";
    for (auto &f : folds) {
      auto tr = fold_ids(refs, f.train);
      Ids valid;
      for (size_t i = 0; i < refs.size(); ++i)
        if (labels.at(f.repeat)[i] == f.fold)
          valid.push_back(refs[i]);
      summary << f.repeat << '\t' << f.fold << '\t' << f.train.n_elem << '\t'
              << (f.valid.n_elem + f.missing_scores) << '\t' << f.reason << '\t'
              << f.missing_scores << '\t'
              << (f.reason.empty() ? f.valid.n_elem : 0) << '\t' << tr.size()
              << '\t' << intersect(tr, layers.g.ids).size() << '\t'
              << intersect(tr, layers.o.ids).size() << '\t' << valid.size()
              << '\t' << intersect(valid, layers.g.ids).size() << '\t'
              << (mask ? 0 : intersect(valid, layers.o.ids).size()) << '\t'
              << availability << '\n';
    }
  });
  return {std::move(metric), std::move(folds), std::move(truth),
          std::move(observed), cap};
}
} // namespace fsb
