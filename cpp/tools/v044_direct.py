"""Compare unprojected and projected observed-frequency fusion under direct GLS."""

import argparse
from pathlib import Path
import numpy as np
from v044_audit import run, values
from v044_selection import read, table

p = argparse.ArgumentParser(description=__doc__)
for name in ("exe", "before", "paired", "out"):
    p.add_argument(name, type=Path)
args = p.parse_args()
args.out.mkdir()
rows = []
for case, weight, policy in [
    ("allele_strict", 0.02, "strict"),
    ("allele_orientation", 0.2, "nearPD"),
]:
    for missing in (0, 4, 24):
        for alpha in (0, weight):
            for flip in ("original", "all", "subset"):
                key = f"{case}-{missing}-{flip}"
                dest = args.out / f"{key}-{alpha}"
                src = args.paired / key / "build"
                run(
                    args.exe,
                    [
                        "fit",
                        *[v for c in "AGO" for v in ("--" + c, src / (c + ".tsv"))],
                        "--pheno",
                        args.before / case / "Y",
                        "--trait",
                        "trait",
                        "--alpha",
                        alpha,
                        "--beta",
                        0.65,
                        "--pd-policy",
                        policy,
                        "--varcomp",
                        "fixed",
                        "--lambda",
                        1,
                        "--write-k",
                        "--solver",
                        "direct",
                    ],
                    dest,
                )
                ids, pred = values(dest)
                v = np.array(
                    [float(read(dest / "model.tsv")[0][c]) for c in ("Vu", "Ve")]
                )
                kr = read(dest / "K.tsv")
                assert [row["ID"] for row in kr] == ids
                k = np.array([[float(row[i]) for i in ids] for row in kr])
                y = np.array(
                    [float(row["trait"]) for row in read(args.before / case / "Y")[:32]]
                )
                h = np.linalg.solve(
                    k[:32, :32] + np.eye(32), np.stack((y, np.ones(32)), axis=1)
                )
                b = h[:, 0].sum() / h[:, 1].sum()
                u = k[:, :32] @ (h[:, 0] - h[:, 1] * b)
                gls_error = np.max(abs(pred - np.stack((u, u + b), axis=1)))
                if flip == "original":
                    base_k = k
                    base = pred.copy()
                    base_ids = ids
                    base_v = v
                assert ids == base_ids
                du, dy = np.max(abs(pred - base), axis=0)
                dv = max(abs(v - base_v))
                cand = pred[32:, 0]
                ref = base[32:, 0]
                changed = sum(
                    (cand[i] - cand[j]) * (ref[i] - ref[j]) <= 0
                    for i in range(len(cand))
                    for j in range(i)
                    if abs(ref[i] - ref[j]) > 1e-8
                )
                rows.append(
                    [
                        case,
                        missing,
                        alpha,
                        flip,
                        du,
                        dy,
                        dv,
                        changed,
                        np.max(abs(k - base_k)),
                        gls_error,
                    ]
                )
                # The fusion can amplify roundoff while conditioning Gss; measure it
                # separately from solver error on the already constructed kernel.
                assert (
                    max(du, dy, dv) < 2e-10 * max(1.0, np.max(abs(base)))
                    and not changed
                )
                assert gls_error < 1e-12 * max(1.0, np.max(abs(pred)))
table(
    args.out / "summary.tsv",
    [
        "case",
        "missing",
        "alpha",
        "flip",
        "max_du",
        "max_dyhat",
        "max_dvar",
        "non_tied_reversals",
        "max_abs_K",
        "matched_K_GLS",
    ],
    rows,
)
