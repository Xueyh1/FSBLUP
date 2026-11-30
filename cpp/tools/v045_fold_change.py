"""Separate the change of numerical solver from invariance to fold relabeling."""

import argparse
from pathlib import Path
import numpy as np
from v044_selection import read, table

p = argparse.ArgumentParser()
for k in ["before", "after", "out"]:
    p.add_argument(k, type=Path)
a = p.parse_args()
a.out.mkdir()
rows = []
details = []
for budget in [0, 512]:
    d0 = a.before / f"fit-{budget}-0"
    d1 = a.after / f"fit-{budget}-0"
    t0 = read(d0 / "tuning.tsv")[0]
    t1 = read(d1 / "tuning.tsv")[0]

    def by_weight(path):
        return {
            (r["alpha"], r["beta"]): float(r["mean"])
            for r in read(path / "search.tsv")
            if r["valid"] == "1"
        }

    x, z = by_weight(d0), by_weight(d1)
    common = x.keys() & z.keys()
    old = read(d0 / "predictions.tsv")
    new = read(d1 / "predictions.tsv")
    assert [r["id"] for r in old] == [r["id"] for r in new]
    delta = np.array(
        [[float(v[k]) - float(w[k]) for k in ("u", "yhat")] for w, v in zip(old, new)]
    )
    for r, v in zip(new, delta):
        details.append([budget, r["id"], r["role"], *v])

    def rank(pred):
        return [
            r["id"]
            for r in sorted(
                [r for r in pred if r["role"] == "candidate"],
                key=lambda r: -float(r["u"]),
            )
        ]

    lo, hi = map(rank, [old, new])
    ks = [int(np.ceil(f * len(hi))) for f in (0.01, 0.05, 0.1)]
    rows.append(
        [
            budget,
            len(x),
            len(z),
            len(common),
            max(abs(x[k] - z[k]) for k in common),
            t0["selected_alpha"],
            t0["selected_beta"],
            t1["selected_alpha"],
            t1["selected_beta"],
            *np.abs(delta).max(axis=0),
            *[len(set(hi[:k]) & set(lo[:k])) for k in ks],
            *ks,
        ]
    )
table(
    a.out / "summary.tsv",
    [
        "budget",
        "old_scored",
        "new_scored",
        "common",
        "common_score_max_change",
        "old_a",
        "old_b",
        "new_a",
        "new_b",
        "max_du",
        "max_dyhat",
        "hit1",
        "hit5",
        "hit10",
        "k1",
        "k5",
        "k10",
    ],
    rows,
)
table(a.out / "per_id.tsv", ["budget", "id", "role", "du", "dyhat"], details)
