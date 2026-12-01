"""Reduce the full panel grid without pooling different workers or BLAS widths."""

import csv
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median

source, target = map(Path, sys.argv[1:])
groups = defaultdict(list)
with source.open() as f:
    for row in csv.DictReader(f, delimiter="\t"):
        if row["warmup"] == "0":
            key = tuple(row[k] for k in ("mode", "storage", "threads", "requested_workers", "width"))
            groups[key].append(row)
assert len(groups) == 74
with target.open("w") as f:
    writer = None
    for key, rows in sorted(groups.items()):
        assert sorted(int(r["repeat"]) for r in rows) == [1, 2, 3, 4, 5]
        def series(name):
            return [float(r[name]) for r in rows]
        seconds = series("wall_s")
        m = median(seconds)
        row = dict(zip(("mode", "storage", "blas", "requested_workers", "width"), key))
        row.update(workers=rows[0]["workers"], actual_panel=rows[0]["panel"], n=5,
                   wall_median_s=m, wall_mad_s=median(abs(x-m) for x in seconds),
                   wall_min_s=min(seconds), wall_max_s=max(seconds))
        for name in ("matvec", "rhs", "feature_bytes", "reads", "read_s", "decode_s",
                     "preconditioner_s", "peak_RSS_KiB"):
            row[name+"_median"] = median(series(name))
        for name in ("true_ratio", "max_du", "max_dyhat", "max_dVu", "max_dVe", "gls_du", "gls_dyhat", "gls_dVu", "gls_dVe"):
            row[name+"_max"] = max(series(name))
        if writer is None:
            writer = csv.DictWriter(f, row, delimiter="\t", lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
