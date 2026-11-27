"""Mendelian simulation. No candidate truth is passed to prepare or fit."""

import argparse, csv, itertools, math, subprocess, time
from pathlib import Path
import numpy as np


def table(path, header, rows):
    with path.open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def generate(d, seed, strength, n=120, m=96, h=8):
    rng = np.random.default_rng(seed)
    gens = 5
    N = n * gens
    ids = [f"g{i // n}-{i % n:03d}" for i in range(N)]
    generation = np.arange(N) // n
    x = np.empty((N, m), dtype=int)
    p = rng.uniform(0.12, 0.46, m)
    x[:n] = rng.binomial(2, p, size=(n, m))
    ped = [[s, "0", "0"] for s in ids[:n]]
    for j in range(n, N):
        prev = (generation[j] - 1) * n
        sire = prev + rng.integers(n // 2)
        dam = prev + n // 2 + rng.integers(n // 2)
        x[j] = (rng.random(m) < x[sire] / 2).astype(int) + (rng.random(m) < x[dam] / 2)
        ped.append([ids[j], ids[sire], ids[dam]])
    w = (x - 2 * p) / np.sqrt(2 * p * (1 - p))
    direct = w @ rng.normal(size=m) / np.sqrt(m)
    genetic = w @ rng.normal(size=(m, h)) / np.sqrt(m)
    batch = generation * 3 + rng.integers(3, size=N)
    environmental = (
        0.6 * rng.normal(size=(N, h)) + 0.8 * rng.normal(size=(gens * 3, h))[batch]
    )
    weights = rng.normal(size=h) / np.sqrt(h)
    gcoef, ecoef = (0.8, 0.25) if strength == "genetic" else (0.25, 1.1)
    omic_g = gcoef * genetic @ weights
    omic_e = ecoef * environmental @ weights
    bv = direct + omic_g
    latent = 2 + bv + omic_e
    y = latent + rng.normal(size=N) * 0.8
    table(d / "P", ["ID", "Sire", "Dam"], ped)
    for name, a in [("S", x), ("O", gcoef * genetic + ecoef * environmental)]:
        table(
            d / name,
            ["ID", *[f"c{j}" for j in range(a.shape[1])]],
            ([s, *r] for s, r in zip(ids, a)),
        )
    table(
        d / "truth.tsv",
        [
            "ID",
            "gen",
            "batch",
            "direct_SNP",
            "omics_genetic",
            "omics_environment",
            "additive_BV",
            "total_latent",
            "phenotype",
        ],
        zip(ids, generation, batch, direct, omic_g, omic_e, bv, latent, y),
    )
    for tag, limit in [("inner", 3), ("final", 4)]:
        table(
            d / tag,
            ["ID", "y"],
            (
                (s, y[i] if generation[i] < limit else "NA")
                for i, s in enumerate(ids)
                if generation[i] <= limit
            ),
        )
    return ids, generation, bv, latent, y


def metrics(pred, truth):
    k = len(pred)
    delta = pred - truth
    v = pred - pred.mean()
    slope = float(v @ (truth - truth.mean()) / (v @ v)) if v @ v > 0 else float("nan")
    left = np.argsort(-pred, kind="stable")
    right = np.argsort(-truth, kind="stable")
    hits = []
    for frac in [0.01, 0.05, 0.1]:
        n = math.ceil(frac * k)
        hits.extend([len(set(left[:n]) & set(right[:n])), n])
    return [
        np.corrcoef(pred, truth)[0, 1] if v @ v > 0 else np.nan,
        np.sqrt(np.mean(delta**2)),
        slope,
        truth.mean() - slope * pred.mean(),
        *hits,
    ]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("exe", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    a.out.mkdir()
    records = []
    for seed, setting in itertools.product((19, 42, 71), ("genetic", "environment")):
        d = a.out / f"{seed}-{setting}"
        d.mkdir()
        ids, gen, bv, latent, y = generate(d, seed, setting)

        def run(cmd):
            proc = subprocess.run(
                list(map(str, [a.exe.resolve(), *cmd])), text=True, capture_output=True
            )
            if proc.returncode:
                raise RuntimeError(proc.stderr)

        run(
            [
                "prepare",
                "--ped",
                d / "P",
                "--snp",
                d / "S",
                "--omics",
                d / "O",
                "--snp-format",
                "2bit",
                "--grm-method",
                "vanraden-observed",
                "--out",
                d / "cache",
            ]
        )
        for model in ["A-only", "G-only", "fusion"]:
            choices = (
                [(0, int(model == "G-only"), l) for l in np.geomspace(0.125, 8, 15)]
                if model != "fusion"
                else [
                    (a, b, l)
                    for a, b in [
                        (0.125, 0.25),
                        (0.25, 0.25),
                        (0.25, 0.5),
                        (0.5, 0.25),
                        (0.625, 0.25),
                    ]
                    for l in [0.125, 1.0, 8.0]
                ]
            )

            def fit(tag, pheno, choice):
                a, b, l = choice
                out = d / tag
                run(
                    [
                        "fit",
                        "--cache",
                        d / "cache",
                        "--cache-backend",
                        "operator",
                        "--pheno",
                        d / pheno,
                        "--trait",
                        "y",
                        "--alpha",
                        a,
                        "--beta",
                        b,
                        "--varcomp",
                        "fixed",
                        "--lambda",
                        l,
                        "--out",
                        out,
                    ]
                )
                return read(out / "predictions.tsv")

            trials = []
            best = 0
            for i, choice in enumerate(choices):
                rows = fit(f"{model}-inner-{i}", "inner", choice)
                pred = [float(r["yhat"]) for r in rows if r["role"] == "candidate"]
                loss = float(np.sqrt(np.mean((pred - y[gen == 3]) ** 2)))
                trials.append([*choice, loss])
                if loss < trials[best][-1] - 1e-12:
                    best = i
            table(
                d / (model + "-inner.tsv"),
                ["alpha", "beta", "lambda", "phenotype_RMSE"],
                trials,
            )
            rows = [
                r
                for r in fit(model + "-final", "final", choices[best])
                if r["role"] == "candidate"
            ]
            assert [r["id"] for r in rows] == list(np.array(ids)[gen == 4])
            for target, t, col in [
                ("additive_BV", bv, "u"),
                ("total_latent", latent, "yhat"),
                ("phenotype", y, "yhat"),
            ]:
                records.append(
                    [
                        seed,
                        setting,
                        model,
                        target,
                        len(rows),
                        *choices[best],
                        *metrics(np.array([float(r[col]) for r in rows]), t[gen == 4]),
                    ]
                )
    header = [
        "seed",
        "setting",
        "model",
        "target",
        "candidates",
        "alpha",
        "beta",
        "lambda",
        "cor",
        "rmse",
        "calibration_slope",
        "calibration_intercept",
        "hit1",
        "k1",
        "hit5",
        "k5",
        "hit10",
        "k10",
    ]
    table(a.out / "selection.tsv", header, records)
    summary = []
    for setting, model, target in itertools.product(
        ("genetic", "environment"),
        ("A-only", "G-only", "fusion"),
        ("additive_BV", "total_latent", "phenotype"),
    ):
        vals = np.array(
            [row[8:] for row in records if row[1:4] == [setting, model, target]], float
        )
        summary.append(
            [
                setting,
                model,
                target,
                *np.column_stack((vals.mean(axis=0), vals.std(axis=0, ddof=1))).ravel(),
            ]
        )
    table(
        a.out / "replicates.tsv",
        [
            "setting",
            "model",
            "target",
            *[k + "_" + s for k in header[8:] for s in ("mean", "sd")],
        ],
        summary,
    )


if __name__ == "__main__":
    main()
