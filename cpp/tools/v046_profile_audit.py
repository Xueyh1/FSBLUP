"""Compute an independent intercept-only contrast REML and GLS reference from raw features.
Run with OPENBLAS_NUM_THREADS=1 in a Slurm allocation. All held-out truth stays in this process.
"""

import argparse
import json
import itertools
import math
import subprocess
from pathlib import Path

import numpy as np
from scipy.linalg import null_space
from scipy.optimize import brentq

from v044_selection import table, read
from v046_benchmark import cohort


def spearman(left, right):
    def ranks(col):
        v = np.array(col)
        return np.array([np.sum(v < x) + (np.sum(v == x) + 1) / 2 for x in v])

    a, b = ranks(left), ranks(right)
    return np.corrcoef(a, b)[0, 1] if np.ptp(a) and np.ptp(b) else np.nan


def matrices(d):
    snp = np.loadtxt(d / "snp", delimiter="\t", skiprows=1, usecols=range(1, 129))
    mic = np.loadtxt(d / "omic", delimiter="\t", skiprows=1, usecols=range(1, 13))
    p = snp.mean(0) / 2
    snp -= 2 * p
    mic -= mic.mean(0)
    mic /= mic.std(0, ddof=1)
    return snp @ snp.T / np.sum(2 * p * (1 - p)), mic @ mic.T / mic.shape[1]


def profile(K, rows, y):
    kt = K[np.ix_(rows, rows)]
    yy = y[rows]
    df = len(rows) - 1
    q = null_space(np.ones((1, len(rows))))
    ev, Q = np.linalg.eigh(q.T @ kt @ q)
    energy = (Q.T @ q.T @ yy) ** 2

    def estimate(t):
        g = 0.0 if np.isinf(t) else np.mean(energy / (ev + t))
        e = energy.mean() if np.isinf(t) else g * t
        h = g * ev + e
        return -0.5 * np.sum(np.log(h) + energy / h), g, e

    if np.ptp(ev) < 1e-12 * ev.mean():
        ell, g, e = estimate(1.0)
    else:
        # Profile derivative in either ratio chart avoids cancellation at infinity.
        def grad(t):
            h = ev + t
            return len(h) * np.sum(energy / h**2) / np.sum(energy / h) - np.sum(1 / h)

        def reciprocal(t):
            h = 1 + t * ev
            return len(h) * np.sum(energy * ev / h**2) / np.sum(energy / h) - np.sum(
                ev / h
            )

        pivot = np.median(ev)
        roots = [0.0, float("inf")]
        for derivative, edge, inverse in [
            (grad, pivot, False),
            (reciprocal, 1 / pivot, True),
        ]:
            grid = np.r_[0.0, edge * np.geomspace(1e-14, 1, 200)]
            values = [derivative(t) for t in grid]
            for lo, hi, dl, dh in zip(grid, grid[1:], values, values[1:]):
                if dl * dh < 0:
                    t = brentq(derivative, lo, hi, xtol=1e-15)
                    roots.append(1 / t if inverse else t)
        ell, g, e = max((estimate(t) for t in roots), key=lambda x: x[0])
    S = np.linalg.solve(
        g * kt + e * np.eye(len(rows)), np.stack((yy, np.ones(len(yy))), axis=1)
    )
    intercept = S[:, 0].sum() / S[:, 1].sum()
    u = g * K[:, rows] @ (S[:, 0] - S[:, 1] * intercept)
    return ell, g, e, u, u + intercept


def run(exe, args, path):
    cmd = [str(x) for x in [exe, *args, "--out", path]]
    (path.parent / (path.name + ".command.json")).write_text(json.dumps(cmd) + "\n")
    r = subprocess.run(cmd, capture_output=True, text=True)
    (path.parent / (path.name + ".log")).write_text(r.stderr)
    (path.parent / (path.name + ".exit")).write_text(str(r.returncode) + "\n")
    return r


def make_oracle(d, weights, grm, omic, refs, folds, y):
    scores = []
    individual = []
    fits = []
    for a, b in weights:
        K = (1 - a - b + 1e-6) * np.eye(len(y)) + b * grm + a * omic
        fold_scores = []
        for label in sorted(set(folds)):
            tr, valid = refs[folds != label], refs[folds == label]
            ell, g, e, u, yhat = profile(K, tr, y)
            loss = np.sqrt(np.mean((yhat[valid] - y[valid]) ** 2))
            fold_scores.append(loss)
            fits.append([a, b, label, ell, g, e, loss])
        ell, g, e, u, yhat = profile(K, refs, y)
        scores.append([a, b, *fold_scores, np.mean(fold_scores)])
        individual.append(np.column_stack([u, yhat]))
    return scores, individual, fits


def prefix_signs(ids, n, seed):
    mask = (1 << 64) - 1

    def mix(x):
        x = (x + 0x9E3779B97F4A7C15) & mask
        x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & mask
        x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & mask
        return x ^ (x >> 31)

    keys = []
    for k in ids:
        key = 14695981039346656037
        for byte in k.encode():
            key = ((key ^ byte) * 1099511628211) & mask
        keys.append(key)
    return np.array(
        [
            [1.0 if (mix(k ^ mix(seed ^ mix(i))) & 1) else -1.0 for i in range(n)]
            for k in keys
        ]
    )


def check_se(exe, case, options, root, ids, refs, labels, y, grm, omic, seed):
    results = []
    paired = read(case / "paired_cv.tsv") if (case / "paired_cv.tsv").is_file() else []
    for row in paired:
        label = int(row["fold"].split("f")[1])
        tr = refs[labels != label]
        cohort = [ids[i] for i in tr]
        if row["shared_prefix"] == "0":
            continue
        budget = int(row["shared_prefix"])
        z = prefix_signs(cohort, budget, seed)
        out = root / f"{case.name}-{label}"
        out.mkdir()
        table(out / "y", ["ID", "trait"], ((x, yy) for x, yy in zip(cohort, y[tr])))
        cols = []
        for side in ["selected", "competitor"]:
            a, b = (float(row[f"{side}_{k}"]) for k in ("alpha", "beta"))
            raw = (1 - a - b) * np.eye(len(y)) + b * grm + a * omic
            # Keep X/y training and probe identifiers identical, supply the same
            # training block to the public CLI and evaluate the log matrix in SciPy.
            table(
                out / (side + "-K"),
                ["ID", *cohort],
                ([x, *r] for x, r in zip(cohort, raw[np.ix_(tr, tr)])),
            )
            dst = out / side
            proc = run(
                exe,
                [
                    "fit",
                    *[v for k in "AGO" for v in ("--" + k, out / (side + "-K"))],
                    "--trait",
                    "trait",
                    "--pheno",
                    out / "y",
                    "--alpha",
                    0,
                    "--beta",
                    0,
                    *options,
                    "--probes",
                    budget,
                    "--max-probes",
                    budget,
                ],
                dst,
            )
            if proc.returncode:
                raise RuntimeError(proc.stderr)
            m = read(dst / "model.tsv")[0]
            g, e = float(m["Vu"]), float(m["Ve"])
            kt = raw[np.ix_(tr, tr)] + 1e-6 * np.eye(len(tr))
            eig, U = np.linalg.eigh(kt)
            vz = g * eig + e
            control = g / np.mean(vz) * (np.sum(z * (kt @ z), axis=0) - np.trace(kt))
            samples = np.log(vz) @ ((U.T @ z) ** 2) - control
            cols.append(samples)
            actual = float(row[side + "_logdet_se"])
            oracle = samples.std(ddof=1) / np.sqrt(budget)
            results.append(
                [case.name, label, side, budget, actual, oracle, abs(actual - oracle)]
            )
        oracle = np.std(cols[0] - cols[1], ddof=1) / np.sqrt(budget)
        actual = float(row["paired_logdet_se"])
        results.append(
            [case.name, label, "paired", budget, actual, oracle, abs(actual - oracle)]
        )
    return results


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("exe", type=Path)
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    d = args.out
    exe = args.exe.resolve()
    cohort(exe, d, 192, 128, 96)
    grm, omic = matrices(d)
    ys = read(d / "y")
    ids = [r["ID"] for r in ys]
    y = np.array([np.nan if r["trait"] == "NA" else float(r["trait"]) for r in ys])
    refs = np.flatnonzero(np.isfinite(y))
    held = np.flatnonzero(~np.isfinite(y))
    weights = [(i / 4, j / 4) for i in range(5) for j in range(5 - i)]
    score_rows = []
    per_id = []
    trials = []
    summary = []
    se_rows = []
    fold_oracles = []
    sdir = d / "independent-se"
    sdir.mkdir()
    for split in [73, 91]:
        labels = np.array([int(r["fold"]) for r in read(d / f"fold-{split}")])
        scores, preds, fits = make_oracle(d, weights, grm, omic, refs, labels, y)
        exact = np.array([r[-1] for r in scores])
        winner = exact.argmin()
        score_rows.extend([[split, *r] for r in scores])
        fold_oracles.extend([[split, *r] for r in fits])
        oracle = preds[winner]
        for seed, cap, storage, nt in itertools.product(
            [19, 42], [32, 128], ["resident", "stream"], [1]
        ):
            out = d / f"fold{split}-seed{seed}-budget{cap}-{storage}"
            opts = [
                "--trace",
                "hutchinson",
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
            ]
            p = run(
                exe,
                [
                    "fit",
                    "--cache",
                    d / "cache",
                    "--cache-backend",
                    "operator",
                    "--cache-storage",
                    storage,
                    "--pheno",
                    d / "y",
                    "--trait",
                    "trait",
                    "--folds-file",
                    d / f"fold-{split}",
                    "--threads",
                    nt,
                    "--search-policy",
                    "grid",
                    "--strict-simplex",
                    "--score-prediction",
                    "yhat",
                    "--metric",
                    "rmse",
                    "--probes",
                    4,
                    "--refine-probes",
                    8,
                    "--refine-budget",
                    cap,
                    "--refine-top",
                    2,
                    "--refine-gap",
                    0.01,
                    *opts,
                ],
                out,
            )
            if p.returncode and not (out / "failure.txt").is_file():
                raise RuntimeError(p.stderr)
            t = read(out / "tuning.tsv")[0]
            sheet = read(out / "screening.tsv")
            a, b = float(t["selected_alpha"]), float(t["selected_beta"])
            idx = weights.index((a, b)) if (a, b) in weights else None
            vals = []
            truth = []
            for i, row in enumerate(sheet):
                assert weights[i] == (float(row["alpha"]), float(row["beta"]))
                value = float(row["review_score"])
                if row["review_status"] == "reviewed":
                    vals.append(value)
                    truth.append(exact[i])
                trials.append(
                    [
                        out.name,
                        *weights[i],
                        row["coarse_score"],
                        row["review_status"],
                        row["reserved_probes"],
                        row["actual_probes"],
                        value,
                        exact[i],
                    ]
                )
            du = dy = np.nan
            top = ["NA"] * 6
            if p.returncode == 0:
                predictions = read(out / "predictions.tsv")
                assert [r["id"] for r in predictions] == ids
                vec = np.array([[float(r["u"]), float(r["yhat"])] for r in predictions])

                def rank(x):
                    return np.argsort(-x[held, 0], kind="stable")

                left, right = rank(oracle), rank(vec)
                top = [
                    x
                    for f in [0.01, 0.05, 0.1]
                    for k in [math.ceil(len(held) * f)]
                    for x in [len(set(left[:k]) & set(right[:k])), k]
                ]
                du, dy = np.max(abs(vec - oracle), axis=0)
                per_id.extend(
                    [[out.name, k, *o, *r] for k, o, r in zip(ids, oracle, vec)]
                )
            base = [
                out.name,
                split,
                seed,
                cap,
                storage,
                *weights[winner],
                a,
                b,
                int(idx != winner),
                int(sheet[winner]["review_status"] != "reviewed"),
                len(vals),
                spearman(vals, truth) if len(vals) > 1 else np.nan,
                float(exact[idx] - exact[winner]) if idx is not None else np.nan,
                du,
                dy,
                *top,
                p.returncode,
                (out / "failure.txt").read_text().strip() if p.returncode else "",
            ]
            summary.append(base)
            if cap == 128 and storage == "resident":
                se_rows.extend(
                    check_se(
                        exe, out, opts, sdir, ids, refs, labels, y, grm, omic, seed
                    )
                )
    table(
        d / "oracle.tsv",
        ["split", "alpha", "beta", "fold1", "fold2", "RMSE"],
        score_rows,
    )
    table(
        d / "fold_variance.tsv",
        ["split", "alpha", "beta", "label", "ell", "Vu", "Ve", "rmse"],
        fold_oracles,
    )
    table(
        d / "trials.tsv",
        [
            "run",
            "alpha",
            "beta",
            "coarse",
            "review_status",
            "reserved",
            "used",
            "fine",
            "oracle",
        ],
        trials,
    )
    table(
        d / "summary.tsv",
        [
            "run",
            "fold_seed",
            "probe_seed",
            "budget",
            "storage",
            "oracle_a",
            "oracle_b",
            "selected_a",
            "selected_b",
            "winner_differs",
            "winner_outside_review",
            "reviewed",
            "Spearman",
            "oracle_regret",
            "max_du",
            "max_dyhat",
            "hit1",
            "k1",
            "hit5",
            "k5",
            "hit10",
            "k10",
            "exit",
            "failure",
        ],
        summary,
    )
    table(
        d / "per_id.tsv",
        ["run", "ID", "oracle_u", "oracle_yhat", "fsblup_u", "fsblup_yhat"],
        per_id,
    )
    table(
        d / "se.tsv",
        ["run", "fold", "estimate", "n", "reported", "independent", "absolute_error"],
        se_rows,
    )
    assert se_rows and max(r[-1] for r in se_rows) < 2e-6, sorted(
        se_rows, key=lambda r: -r[-1]
    )[:3]


if __name__ == "__main__":
    main()
