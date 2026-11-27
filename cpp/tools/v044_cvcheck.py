"""Check label invariance by physical ID and stress ordering and parallel scheduling."""

import argparse, subprocess
from pathlib import Path
import numpy as np
from v044_selection import table, read

p = argparse.ArgumentParser()
p.add_argument("exe", type=Path)
p.add_argument("replay", type=Path)
p.add_argument("out", type=Path)
a = p.parse_args()
d = a.replay / "replay_fold_renaming"
a.out.mkdir()
summary = []
for budget in [0, 512]:
    baseline = read(d / f"fit-{budget}-0" / "search.tsv")
    key = lambda r: (r["alpha"], r["beta"])
    values = {key(r): float(r["mean"]) for r in baseline if r["valid"] == "1"}
    ref = {
        r["id"]: np.array([float(r["u"]), float(r["yhat"])])
        for r in read(d / f"fit-{budget}-0" / "predictions.tsv")
    }
    for variant in ["swapped", "permuted"]:
        out = d / f"fit-{budget}-1"
        if variant == "permuted":
            rows = read(d / "y.tsv")
            rng = np.random.default_rng(902)
            rng.shuffle(rows)
            y = a.out / f"y{budget}"
            table(y, rows[0], (r.values() for r in rows))
            out = a.out / f"fit{budget}"
            cmd = [
                a.exe,
                "fit",
                "--cache",
                d / "cache",
                "--pheno",
                y,
                "--trait",
                "trait",
                "--folds-file",
                d / "folds1.tsv",
                "--metric",
                "rmse",
                "--strict-simplex",
                "--search-policy",
                "grid",
                "--retry-policy",
                "rounds",
                "--trace",
                "hutchinson",
                "--probe-solver",
                "lanczos",
                "--slq-depth",
                36,
                "--trace-rank",
                16,
                "--probes",
                4,
                "--max-probes",
                32,
                "--mc-tol",
                ".18",
                "--retry-probes",
                budget,
                "--probe-seed",
                19,
                "--memory-mb",
                256,
                "--parallel",
                "weights",
                "--threads",
                1,
                "--out",
                out,
            ]
            result = subprocess.run(list(map(str, cmd)), capture_output=True, text=True)
            assert result.returncode == 0, result.stderr
        tr = read(out / "search.tsv")
        scores = {key(r): float(r["mean"]) for r in tr if r["valid"] == "1"}
        assert scores.keys() == values.keys()
        pred = read(out / "predictions.tsv")
        du, dy = np.max(
            [abs(ref[r["id"]] - [float(r["u"]), float(r["yhat"])]) for r in pred],
            axis=0,
        )
        md = max(abs(scores[k] - values[k]) for k in scores)
        assert max(du, dy, md) < 1e-6, (du, dy, md)
        t = read(out / "tuning.tsv")[0]
        summary.append(
            [
                budget,
                variant,
                len(scores),
                md,
                t["selected_alpha"],
                t["selected_beta"],
                du,
                dy,
                t["fold_attempts"],
                t["retry_used"],
            ]
        )
table(
    a.out / "summary.tsv",
    [
        "budget",
        "variant",
        "scored",
        "max_score_delta",
        "alpha",
        "beta",
        "max_du",
        "max_dyhat",
        "attempts",
        "consumed",
    ],
    summary,
)
