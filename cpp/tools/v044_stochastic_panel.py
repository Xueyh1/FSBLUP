"""Repeat the deep random-REML fit with more workspace and compare every ID."""

import argparse
from pathlib import Path
from v044_audit import run, values
from v044_selection import read, table
import numpy as np

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("exe", type=Path)
p.add_argument("replay", type=Path)
p.add_argument("out", type=Path)
args = p.parse_args()
root = args.replay / "pedigree_panel"
dest = args.out
run(
    args.exe,
    [
        "fit",
        "--cache",
        root / "cache-lines",
        "--cache-backend",
        "operator",
        "--cache-storage",
        "stream",
        "--pheno",
        root / "Y",
        "--trait",
        "trait",
        "--covar",
        ",".join(f"x{i}" for i in range(1, 192)),
        "--alpha",
        0,
        "--beta",
        0,
        "--varcomp",
        "ai-reml",
        "--trace",
        "hutchinson",
        "--probes",
        2,
        "--max-probes",
        2,
        "--slq-depth",
        2,
        "--probe-batch",
        1,
        "--mode-policy",
        "local",
        "--pcg-rtol",
        ".01",
        "--mc-tol",
        10,
        "--slq-tol",
        1,
        "--reml-tol",
        ".1",
        "--reml-maxiter",
        12,
        "--memory-mb",
        128,
        "--threads",
        1,
        "--log-level",
        "error",
    ],
    dest,
)
small = root / "lines-192"
ids, base = values(small)
ids2, large = values(dest)
assert ids == ids2
delta = large - base
table(
    dest / "differences.tsv",
    ["id", "du", "dyhat"],
    ([i, *row] for i, row in zip(ids, delta)),
)
rows = []
for folder, cap in [(small, 32), (dest, 128)]:

    def first(name):
        return read(folder / (name + ".tsv"))[0]

    fit, usage, cost, rt = map(
        first, ["model", "cache_usage", "pcg_summary", "runtime"]
    )
    rows.append(
        [
            cap,
            fit["status"],
            fit["Vu"],
            fit["Ve"],
            usage["pedigree_requested_rhs"],
            usage["pedigree_panel"],
            usage["pedigree_temp_bytes"],
            usage["pedigree_rhs"],
            cost["probes"],
            cost["matvec"],
            rt["wall_seconds"],
            rt["peak_rss_kib"],
            *np.max(abs(delta), axis=0),
        ]
    )
table(
    dest / "budget-comparison.tsv",
    [
        "cap",
        "status",
        "Vu",
        "Ve",
        "requested",
        "panel",
        "temp_bytes",
        "propagated_rhs",
        "probes",
        "matvec",
        "wall",
        "rss_kib",
        "max_abs_du",
        "max_abs_dyhat",
    ],
    rows,
)
assert np.max(abs(delta)) < 1e-8
assert np.allclose(
    np.array(rows[0][2:4], float), np.array(rows[1][2:4], float), rtol=1e-9
)
