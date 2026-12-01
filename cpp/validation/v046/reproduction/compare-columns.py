"""Check every pre-existing TSV field, with explicit exceptions for process measurements."""

import argparse
import csv
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("baseline", type=Path)
p.add_argument("final", type=Path)
p.add_argument("out", type=Path)
a = p.parse_args()
measurements = {
    "cache_usage.tsv": {"read_seconds", "decode_seconds", "pedigree_seconds"},
    "timing.tsv": {"seconds"},
    "runtime.tsv": {"wall_seconds", "peak_rss_kib"},
}
for name in ["pcg_summary.tsv", "cv_pcg_summary.tsv"]:
    measurements[name] = {
        "operator_s",
        "estimation_s",
        "gls_s",
        "predict_s",
        "likelihood_comparison_s",
        "prec_seconds",
    }
rows = []
for path in sorted(a.baseline.glob("*.tsv")):
    with path.open() as f, (a.final / path.name).open() as g:
        left = csv.DictReader(f, delimiter="\t")
        right = csv.DictReader(g, delimiter="\t")
        keys = left.fieldnames
        assert keys == [k for k in right.fieldnames if k in keys]
        old = list(left)
        new = list(right)
    assert len(old) == len(new)
    diff = [k for k in keys if any(x[k] != y[k] for x, y in zip(old, new))]
    assert not set(diff) - measurements.get(path.name, set()), (path.name, diff)
    rows.append([path.name, len(old), len(keys), ",".join(diff) or "none"])
with a.out.open("w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["output", "rows", "original_columns", "changed_measurements"])
    w.writerows(rows)
