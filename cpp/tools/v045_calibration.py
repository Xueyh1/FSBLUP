"""Independent matched/legacy BB000 and observed-weight rank comparison."""

import argparse, sys
from pathlib import Path
import numpy as np
from v044_selection import read, table
from v044_audit import run, values

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "validation/v045/replay"))
from replay_b_calibration import oracle, kernel_table


def kernel(p):
    r = read(p)
    ids = list(r[0])[1:]
    return ids, np.array([[float(row[i]) for i in ids] for row in r])


p = argparse.ArgumentParser()
for v in ("exe", "replay", "out"):
    p.add_argument(v, type=Path)
a = p.parse_args()
a.out.mkdir()
d = a.replay / "calibration"
rows = []
diff = []
ids, g = kernel(d / "G")
oi, o = kernel(d / "O-1p0")
s = [ids.index(i) for i in oi]
y = np.array([float(r["trait"]) for r in read(d / "Y")[:32]])
for solver in ("direct", "pcg"):
    for alpha in (0, 0.4):
        for mode in ("legacy-bb000", "match-moments"):
            for factor in (
                (1.0, 1.2, 2.0)
                if mode == "legacy-bb000"
                else (1.0, 1.2, 2.0, 1e-17, 1e8)
            ):
                name = f"{solver}-{alpha}-{mode}-{factor}"
                out = a.out / name
                op = a.out / f"O-{factor}.tsv"
                kernel_table(op, oi, o * factor)
                run(
                    a.exe,
                    [
                        "fit",
                        "--A",
                        d / "A",
                        "--G",
                        d / "G",
                        "--O",
                        op,
                        "--pheno",
                        d / "Y",
                        "--id",
                        "id",
                        "--trait",
                        "trait",
                        "--alpha",
                        alpha,
                        "--beta",
                        0.6,
                        "--varcomp",
                        "fixed",
                        "--lambda",
                        1,
                        "--pd-policy",
                        "strict",
                        "--write-k",
                        "--solver",
                        solver,
                        "--b-calibration",
                        mode,
                    ],
                    out,
                )
                order, pred = values(out)
                _, k = kernel(out / "K.tsv")
                assert ids == order
                ref, u, _, _ = oracle(
                    g,
                    o * factor,
                    s,
                    y,
                    alpha,
                    0.6,
                    "matched" if mode == "match-moments" else "legacy",
                )
                if factor == 1:
                    orig_k, orig_p = k, pred
                oracle_k = abs(k - ref).max()
                oracle_u = abs(pred[32:, 0] - u).max()
                delta = np.max(abs(pred - orig_p), axis=0)
                dk = np.max(abs(k - orig_k))
                assert oracle_k < 1e-10 and oracle_u < 1e-9
                rank = sum(
                    (pred[i, 0] - pred[j, 0]) * (orig_p[i, 0] - orig_p[j, 0]) <= 0
                    for i in range(32, 64)
                    for j in range(32, i)
                    if abs(orig_p[i, 0] - orig_p[j, 0]) > 1e-8
                )
                if mode == "match-moments":
                    assert max(dk, *delta) < 1e-10 and rank == 0
                c = read(out / "b_calibration.tsv")[0]
                rows.append(
                    [
                        solver,
                        alpha,
                        mode,
                        factor,
                        dk,
                        *delta,
                        oracle_k,
                        oracle_u,
                        rank,
                        order[32 + np.argmax(pred[32:, 0])],
                        c["after_all_mean"],
                        c["after_diag_mean"],
                        c["g_all_mean"],
                        c["g_diag_mean"],
                    ]
                )
                for i, id in enumerate(order):
                    diff.append([name, id, *pred[i], *(pred[i] - orig_p[i])])
table(
    a.out / "metrics.tsv",
    [
        "solver",
        "alpha",
        "method",
        "scale",
        "max_K",
        "du",
        "dyhat",
        "oracle_K",
        "oracle_u",
        "reversals",
        "top",
        "cal_mean",
        "cal_diag",
        "g_mean",
        "g_diag",
    ],
    rows,
)
table(a.out / "per_id.tsv", ["case", "id", "u", "yhat", "du", "dyhat"], diff)
