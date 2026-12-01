"""Repeat stochastic search variants with identical candidate points and validation inputs."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import time

import numpy as np
from v044_selection import table, read


def call(exe, args, out):
    started = time.monotonic()
    result = subprocess.run(
        [str(x) for x in (exe, *args, "--out", out)],
        text=True,
        capture_output=True,
    )
    out.with_suffix(".stderr").write_text(result.stderr)
    return result.returncode, time.monotonic() - started


def cohort(exe, d, n, snps, refs):
    d.mkdir()
    rng = np.random.default_rng(4762)
    ids = [f"k{i:06}" for i in range(n)]
    x = rng.binomial(2, 0.35, size=(n, snps)).astype(np.int8)
    o = rng.normal(size=(n, 12))
    direct = x @ rng.normal(size=snps) / np.sqrt(snps)
    truth = direct + o @ rng.normal(size=12) / np.sqrt(12)
    y = truth + rng.normal(scale=0.65, size=n)
    keep = min(refs, n - 8)
    table(d / "ped", ["ID", "Sire", "Dam"], ((k, 0, 0) for k in ids))
    for v, name in [(x, "snp"), (o, "omic")]:
        table(
            d / name,
            ["ID", *[f"m{i}" for i in range(v.shape[1])]],
            ([k, *r] for k, r in zip(ids, v)),
        )
    covars = rng.normal(size=(n, 7))
    table(
        d / "y",
        ["ID", "trait", *[f"x{i}" for i in range(7)]],
        ([k, y[i] if i < keep else "NA", *covars[i]] for i, k in enumerate(ids)),
    )
    table(d / "truth.tsv", ["ID", "genetic", "phenotype"], zip(ids, truth, y))
    assert (
        call(
            exe,
            [
                "prepare",
                "--ped",
                d / "ped",
                "--snp",
                d / "snp",
                "--omics",
                d / "omic",
                "--snp-format",
                "2bit",
                "--grm-method",
                "vanraden-observed",
            ],
            d / "cache",
        )[0]
        == 0
    )
    for seed in (73, 91):
        rg = np.random.default_rng(seed)
        labels = np.zeros(keep, int)
        labels[rg.permutation(keep)[keep // 2 :]] = 1
        table(
            d / f"fold-{seed}",
            ["repeat", "fold", "id"],
            ((1, 1 + f, k) for f, k in zip(labels, ids)),
        )
    (d / "config.json").write_text(
        json.dumps(
            dict(
                individuals=n,
                snps=snps,
                reference=keep,
                seed=4762,
                affinity=sorted(os.sched_getaffinity(0)),
            ),
            indent=2,
        )
        + "\n"
    )


def trial(exe, d, case, seed, split, threads, storage, extra):
    out = d / case
    cmd = [
        "fit",
        "--cache",
        d / "cache",
        "--pheno",
        d / "y",
        "--trait",
        "trait",
        "--folds-file",
        d / f"fold-{split}",
        "--strict-simplex",
        "--search-policy",
        "grid",
        "--metric",
        "rmse",
        "--score-prediction",
        "yhat",
        "--memory-mb",
        768,
        "--threads",
        threads,
        "--cache-storage",
        storage,
        "--cache-backend",
        "operator",
    ]
    if case.startswith("oracle"):
        cmd = cmd[: cmd.index("--cache-storage")] + [
            "--cache-backend",
            "dense",
            "--solver",
            "direct",
            "--varcomp",
            "profile-reml",
        ]
    elif case.startswith("panel"):
        cmd += [
            "--varcomp",
            "fixed",
            "--lambda",
            "1",
            "--alpha",
            ".25",
            "--beta",
            ".5",
            "--covar",
            ",".join(f"x{i}" for i in range(7)),
            "--preconditioner",
            "nystrom",
            "--pcg-rank",
            "24",
        ]
        for opt in [
            "--folds-file",
            "--search-policy",
            "--metric",
            "--score-prediction",
        ]:
            i = cmd.index(opt)
            del cmd[i : i + 2]
        cmd += extra
    else:
        cmd += [
            "--trace",
            "hutchinson",
            "--probe-solver",
            "lanczos",
            "--probe-seed",
            seed,
            "--trace-rank",
            12,
            "--slq-depth",
            24,
            "--slq-tol",
            ".005",
            "--mc-tol",
            ".45",
            "--reml-tol",
            "1e-6",
            "--pcg-rtol",
            "1e-9",
            *extra,
        ]
    (d / (case + ".command.json")).write_text(
        json.dumps([str(v) for v in (exe, *cmd, "--out", out)]) + "\n"
    )
    code, wall = call(exe, cmd, out)

    def lookup(file):
        p = out / (file + ".tsv")
        return read(p)[0] if p.is_file() else {}

    rt, t, k = map(lookup, ("runtime", "tuning", "cache_usage"))
    audits = [row for p in out.glob("*pcg_summary.tsv") for row in read(p)]
    return dict(
        case=case,
        seed=seed,
        fold_seed=split,
        threads=threads,
        storage=storage,
        exit=code,
        wall=wall,
        rss=rt.get("peak_rss_kib", "NA"),
        score=t.get("selected_score", t.get("selection_score", "NA")),
        alpha=t.get("selected_alpha", "NA"),
        beta=t.get("selected_beta", "NA"),
        scored=t.get("candidates_scored", "NA"),
        approved=t.get("approved_scoring_points", "NA"),
        unresolved=t.get("unresolved_challengers", "NA"),
        feature_bytes=k.get("feature_bytes", "NA"),
        comparison_s=sum(float(a["likelihood_comparison_s"]) for a in audits),
        rhs=sum(int(a["rhs"]) for a in audits),
        matvec=sum(int(a["matvec"]) for a in audits),
        probes=sum(int(a["probes"]) for a in audits),
        residual=max(
            (float(a["max_true_residual_over_tolerance"]) for a in audits), default=0
        ),
    )


def compare(d, left, right):
    pred = []
    for run in (left, right):
        p = d / run / "predictions.tsv"
        if not p.is_file():
            return []
        pred.append(read(p))
    a, b = pred
    assert [(r["id"], r["role"]) for r in a] == [(r["id"], r["role"]) for r in b]
    ranked = [
        sorted(
            [r for r in rows if r["role"] == "candidate"], key=lambda r: -float(r["u"])
        )
        for rows in pred
    ]
    n = len(ranked[0])
    du = max(abs(float(x["u"]) - float(y["u"])) for x, y in zip(a, b))
    dy = max(abs(float(x["yhat"]) - float(y["yhat"])) for x, y in zip(a, b))
    return [
        [
            left,
            right,
            frac,
            k,
            len({r["id"] for r in ranked[0][:k]} & {r["id"] for r in ranked[1][:k]}),
            du,
            dy,
        ]
        for frac in (1, 5, 10)
        for k in [(frac * n + 99) // 100]
    ]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("old", "new", "out"):
        p.add_argument(k, type=Path)
    p.add_argument("--size", type=int, default=420)
    p.add_argument("--snps", type=int, default=96)
    p.add_argument("--reference", type=int, default=220)
    p.add_argument("--oracle", action="store_true")
    cfg = p.parse_args()
    d = cfg.out
    cohort(cfg.new, d, cfg.size, cfg.snps, cfg.reference)
    rows = []
    pairs = []
    if cfg.oracle:
        for split in (73, 91):
            rows.append(
                trial(cfg.new, d, f"oracle-{split}", 19, split, 1, "stream", [])
            )
    # Coarse visits use 4 probes/fold; 512 is a per-search total cap in both
    # staged arms. Uniform high precision fits the same grid at 16/fold.
    for i, (seed, split, threads, storage) in enumerate(
        [
            (19, 73, 1, "resident"),
            (19, 73, 1, "resident"),
            (19, 73, 1, "resident"),
            (42, 91, 2, "stream"),
        ][: 4 if cfg.oracle else 3]
    ):
        staged = [
            "--probes",
            4,
            "--refine-probes",
            16,
            "--refine-budget",
            160 if i % 2 == 0 else 256,
            "--refine-top",
            5,
            "--refine-gap",
            ".02",
        ]
        options = {
            "baseline": (cfg.old, ["--probes", 16, "--max-probes", 16]),
            "staged": (cfg.new, staged),
            "checked": (cfg.new, ["--probes", 4, "--max-probes", 4]),
            "screened": (
                cfg.new,
                ["--probes", 4, "--max-probes", 4, "--likelihood-compare", "screened"],
            ),
        }
        for label in list(options) if i % 2 == 0 else list(reversed(options)):
            exe, extra = options[label]
            name = f"{label}-{i}"
            rows.append(trial(exe, d, name, seed, split, threads, storage, extra))
        for lhs, rhs in [
            (f"baseline-{i}", f"staged-{i}"),
            (f"checked-{i}", f"screened-{i}"),
            (f"oracle-{split}", f"staged-{i}"),
        ]:
            pairs.extend(compare(d, lhs, rhs))
        table(d / "runs.tsv", list(rows[0]), (r.values() for r in rows))
    for label, panel in (("panel-scalar", []), ("panel-batch", ["--design-panel", 4])):
        rows.append(trial(cfg.new, d, label, 19, 73, 1, "stream", panel))
    pairs.extend(compare(d, "panel-scalar", "panel-batch"))
    table(d / "runs.tsv", list(rows[0]), (r.values() for r in rows))
    table(
        d / "overlap.tsv",
        ["reference", "run", "percent", "k", "overlap", "max_du", "max_dyhat"],
        pairs,
    )


if __name__ == "__main__":
    main()
