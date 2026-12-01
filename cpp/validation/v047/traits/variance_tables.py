"""Compare model and prediction TSVs directly, including stochastic log-likelihood."""
import csv
import gzip
import math
import sys
from collections import defaultdict
from pathlib import Path

target = Path(sys.argv[1])
observations = []
diagnostics = []
per_id = []
for arg in sys.argv[2:]:
    name, directory = arg.split("=", 1)
    path = Path(directory)
    with (path / "state.tsv").open() as f:
        state = list(csv.DictReader(f, delimiter="\t"))
    with (path / "predictions.tsv").open() as f:
        predictions = list(csv.DictReader(f, delimiter="\t"))
    for rows, merged in ((state, diagnostics), (predictions, per_id)):
        merged.extend(dict(case=name, **r) for r in rows)
    cases = defaultdict(dict)
    for r in state:
        key = tuple(r[c] for c in ("estimator", "trace", "preconditioner"))
        cases[key][(r["mode"], r["trait"])] = r
    for (method, trace, prec), logs in sorted(cases.items()):
        vals = {quantity: [] for quantity in ("u", "yhat", "Vu", "Ve", "lik")}
        successes = []
        for t in map(str, range(4)):
            m = logs["independent", t]
            if math.isfinite(float(m["Vu"])):
                successes.append(t)
            g = logs.get(("group", t))
            if g is None:
                continue
            assert m["status"] == g["status"]
            for field in ("Vu", "Ve", "lik"):
                a, b = float(m[field]), float(g[field])
                assert math.isfinite(a) and math.isfinite(b)
                vals[field].append(abs(a - b))
        pair_ids = lambda mode: [
            r for r in predictions if (r["estimator"], r["trace"], r["preconditioner"], r["mode"])
            == (method, trace, prec, mode)]
        a, b = pair_ids("independent"), pair_ids("group")
        if b:
            assert [(r["trait"], r["id"]) for r in a] == [(r["trait"], r["id"]) for r in b]
            for left, right in zip(a, b):
                for field in ("u", "yhat"):
                    delta = abs(float(left[field]) - float(right[field]))
                    assert math.isfinite(delta)
                    vals[field].append(delta)
        row = dict(case=name, estimator=method, trace=trace, preconditioner=prec,
                   independent_completed=len(successes), grouped_completed=len(vals["Vu"]),
                   compared_IDs=len(b))
        for field, differences in vals.items():
            row["max_abs_"+field] = max(differences) if differences else "NA"
            assert not differences or max(differences) <= 1e-8
        observations.append(row)
def save(path, rows):
    f = gzip.open(path, "wt") if path.suffix == ".gz" else path.open("w")
    with f:
        w = csv.DictWriter(f, rows[0].keys(), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
save(target / "variance-pairs.tsv", observations)
save(target / "variance-states.tsv", diagnostics)
save(target / "variance-predictions.tsv.gz", per_id)
