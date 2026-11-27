"""Collect numeric evidence from archived CLI results (no model refits)."""

import argparse, statistics as st, itertools, shutil
from pathlib import Path
import numpy as np
from v044_selection import table, read


def save(p, rs):
    if rs:
        keys = list(dict.fromkeys(k for r in rs for k in r))
        table(p, keys, ([r.get(k, "NA") for k in keys] for r in rs))


def copy(p, q):
    if p.is_file():
        q.parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(p, q)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    d = a.root
    v = a.out
    v.mkdir(exist_ok=True, parents=True)
    paths = [
        "allele_orientation/orientation",
        "allele_strict/orientation",
        "replay_opposite_faces/summary",
        "replay_fold_renaming/fold_numbering",
        "replay_fold_renaming/fold_numbering_ranks",
        "score_targets/observed",
        "score_targets/pearson_units",
        "pedigree_panel/fixed_panel",
        "pedigree_panel/observed",
        "audit_panel_targets/targets",
    ]
    diffs = []
    for label, root in [("before", d / "before"), ("after", d / "final/after")]:
        for file in paths:
            copy(root / (file + ".tsv"), v / label / (file.replace("/", "-") + ".tsv"))
        f = root / "replay_opposite_faces"
        rows = read(f / "summary.tsv")
        oracle = max(
            [r for r in rows if r["method"] == "independent"],
            key=lambda r: float(r["contrast_loglik"]),
        )
        inputs = read(f / "K.tsv")
        ids = [r["id"] for r in inputs]
        K = np.array([[float(r[i]) for i in ids] for r in inputs]) + 1e-6 * np.eye(
            len(ids)
        )
        y = np.array([float(r["y"]) for r in read(f / "y.tsv") if r["y"] != "NA"])
        n = len(y)
        g, e = float(oracle["Vu"]), float(oracle["Ve"])
        solved = np.linalg.solve(
            g * K[:n, :n] + e * np.eye(n), np.stack((y, np.ones(n)), axis=1)
        )
        b = solved[:, 0].sum() / solved[:, 1].sum()
        u = g * K[:, :n] @ (solved[:, 0] - solved[:, 1] * b)
        for row in rows:
            if row["exit"] != "0":
                continue
            out = f / row["method"]
            pred = read(out / "predictions.tsv")
            pcg = read(out / "pcg_summary.tsv")[0]
            rt = read(out / "runtime.tsv")[0]
            assert [r["id"] for r in pred] == ids
            for i, r in enumerate(pred):
                diffs.append(
                    dict(
                        version=label,
                        method=row["method"],
                        id=ids[i],
                        role=r["role"],
                        reference=u[i],
                        du=float(r["u"]) - u[i],
                        dyhat=float(r["yhat"]) - u[i] - b,
                        dlik=float(row["contrast_loglik"])
                        - float(oracle["contrast_loglik"]),
                        rhs=pcg["rhs"],
                        matvec=pcg["matvec"],
                        probes=pcg["probes"],
                        updates=pcg["updates"],
                        wall_s=rt["wall_seconds"],
                    )
                )
                if label == "after" and row["method"] != "profile-reml-direct":
                    assert abs(diffs[-1]["du"]) < 1e-6 and abs(diffs[-1]["dlik"]) < 1e-7
    save(v / "face-errors.tsv", diffs)
    for path in [
        "paired/alleles",
        "paired/scores",
        "paired/pedigree",
        "cvcheck/summary",
        "selection/selection",
        "selection/replicates",
        "direct-gls/summary",
        "floor-check/summary",
        "stochastic-128/budget-comparison",
    ]:
        copy(d / "final" / (path + ".tsv"), v / (path.replace("/", "-") + ".tsv"))
    rt = read(d / "final/paired/pedigree.tsv")
    key = lambda r: (r["ancestry"], r["cap"], r["threads"], r["version"])
    sums = []
    for _, group in itertools.groupby(sorted(rt, key=key), key):
        group = list(group)
        row = group[0].copy()
        del row["rep"]
        for k in ("wall", "rss", "ancestor_s"):
            if not row[k]:
                continue
            vals = [float(r[k]) for r in group]
            row[k] = st.median(vals)
            row[k + "_MAD"] = st.median(abs(x - row[k]) for x in vals)
        sums.append(row)
    save(v / "pedigree-medians.tsv", sums)
    for source, dest in [
        ("final/previous-six/exits.txt", "previous-six.txt"),
        ("final/previous-six/feature_panel/observed.tsv", "feature-60000.tsv"),
        ("final/previous-six/connected_c/observed.tsv", "connected-C.tsv"),
        ("final/after/exits.txt", "after/exits.txt"),
        ("final/edges/cache/G.stats.tsv", "edge-SNP-stats.tsv"),
        ("final/singular.tsv", "singular.tsv"),
        ("official.json", "official.json"),
        ("final/clean/smoke.log", "clean-smoke.log"),
        ("wide-resource.txt", "wide-resource.txt"),
        ("wide-confirm.log", "wide-confirm.log"),
        ("wide-confirm.exit", "wide-confirm.exit"),
        ("wide-final.log", "wide-final.log"),
        ("wide-final.exit", "wide-final.exit"),
    ]:
        copy(d / source, v / dest)
    checks = []
    for n in [1, 2, 3]:
        bd = d / f"audit-{n}"
        row = {"batch": n}
        for mode in ("release", "asan", "tsan", "mem"):
            f = bd / (mode + "-tests.log")
            row[mode] = (
                next(
                    (l for l in f.read_text().splitlines() if "% tests passed" in l),
                    "running",
                )
                if f.exists()
                else "pending"
            )
            copy(f, v / f"batch-{n}" / f.name)
        for f in ["lifetime.tsv", "valgrind-lifetime.log", "controls/summary.tsv"]:
            copy(bd / f, v / f"batch-{n}" / f)
        life = read(bd / "lifetime.tsv") if (bd / "lifetime.tsv").is_file() else []
        row.update(
            iterations=life[-1]["iteration"] if life else None,
            fd=life[-1]["fds"] if life else None,
            threads=life[-1]["threads"] if life else None,
        )
        checks.append(row)
    save(v / "batches.tsv", checks)
    # Keep the byte-exact originals in the run archive. Quote empty final TSV
    # fields in the compact Git copies, preserving the number of columns.
    for path in v.rglob("*"):
        if path.suffix not in (".tsv", ".txt", ".log") or path.parent.name == "replay":
            continue
        content = path.read_text().splitlines()
        content = [
            (line + '""')
            if path.suffix == ".tsv" and line.endswith("\t")
            else line.rstrip()
            for line in content
        ]
        path.write_text("\n".join(content).rstrip("\n") + "\n")


if __name__ == "__main__":
    main()
