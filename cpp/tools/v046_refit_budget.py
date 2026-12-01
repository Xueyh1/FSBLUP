"""Retry only the frozen winning weight of a failed deployment fit with a larger solver budget."""

import argparse
from pathlib import Path
import numpy as np
from v044_selection import read, table
from v046_profile_audit import matrices, profile, run

p = argparse.ArgumentParser()
p.add_argument("exe", type=Path)
p.add_argument("audit", type=Path)
p.add_argument("out", type=Path)
a = p.parse_args()
a.out.mkdir()
d = a.audit
ys = read(d / "y")
y = np.array([float(r["trait"]) if r["trait"] != "NA" else np.nan for r in ys])
refs = np.flatnonzero(np.isfinite(y))
held = np.flatnonzero(~np.isfinite(y))
g, o = matrices(d)
trials = read(d / "summary.tsv")
seen = set()
rows = []
for trial in trials:
    if trial["exit"] == "0":
        continue
    seed = int(trial["probe_seed"])
    alpha = float(trial["selected_a"])
    beta = float(trial["selected_b"])
    key = (seed, alpha, beta)
    if key in seen:
        continue
    seen.add(key)
    _, _, _, u, yhat = profile(
        (1 - alpha - beta + 1e-6) * np.eye(len(y)) + alpha * o + beta * g, refs, y
    )
    best = np.argsort(-u[held], kind="stable")
    for prefix, cap in [(8, 8), (8, 32), (8, 128), (8, 256), (16, 32), (32, 32)]:
        dest = a.out / f"seed{seed}-{alpha}-{beta}-{prefix}-{cap}"
        cmd = [
            "fit",
            "--cache",
            d / "cache",
            "--cache-storage",
            "resident",
            "--cache-backend",
            "operator",
            "--pheno",
            d / "y",
            "--trait",
            "trait",
            "--alpha",
            alpha,
            "--beta",
            beta,
            "--trace",
            "hutchinson",
            "--probes",
            prefix,
            "--probe-seed",
            seed,
            "--slq-depth",
            48,
            "--mc-tol",
            ".8",
            "--reml-tol",
            "1e-7",
            "--slq-tol",
            "1e-5",
            "--max-probes",
            cap,
        ]
        r = run(a.exe.resolve(), cmd, dest)
        audit = read(dest / "pcg_summary.tsv")[0]
        if r.returncode:
            values = ["NA"] * 5
            reason = (dest / "failure.txt").read_text().strip()
        else:
            pred = read(dest / "predictions.tsv")
            v = np.array([float(z["u"]) for z in pred])
            ph = np.array([float(z["yhat"]) for z in pred])
            rank = np.argsort(-v[held], kind="stable")
            values = [
                max(abs(v - u)),
                max(abs(ph - yhat)),
                *[len(set(rank[:k]) & set(best[:k])) for k in (1, 5, 10)],
            ]
            reason = read(dest / "model.tsv")[0]["status"]
        rows.append(
            [
                seed,
                alpha,
                beta,
                prefix,
                cap,
                r.returncode,
                reason,
                audit["probes"],
                audit["rhs"],
                audit["matvec"],
                *values,
            ]
        )
table(
    a.out / "refits.tsv",
    [
        "seed",
        "alpha",
        "beta",
        "prefix",
        "max_probes",
        "exit",
        "status",
        "actual_probes",
        "rhs",
        "matvec",
        "du_oracle",
        "dyhat_oracle",
        "hits1of1",
        "hits5of5",
        "hits10of10",
    ],
    rows,
)
