"""Replay the v0.4.3 panel, distinguish its SNP and independent omics targets.

Usage: python audit_panel_targets.py /path/to/fsblup /path/to/FSBLUP/cpp NEW_OUT
Append --existing-panel DIRECTORY to reuse output of tools/v043_panel.py --n 10000.
"""
import argparse
import csv
import math
import os
from pathlib import Path
import subprocess
import sys

import numpy as np


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def targets(panel):
    n, m, h = 10000, 32, 8
    rng = np.random.default_rng(743)
    x = rng.binomial(2, 0.37, (n, m))
    z = rng.normal(size=(n, h))
    genetic = 0.85 * ((x - 0.74) @ rng.normal(size=m)) / np.sqrt(0.4662 * m)
    omic = 0.5 * (z @ rng.normal(size=h)) / np.sqrt(h)
    truth = rows(panel / "inputs" / "truth")
    ids = [r["ID"] for r in truth]
    assert ids == [f"g{i:05d}" for i in range(n)]
    np.testing.assert_allclose([float(r["u"]) for r in truth], genetic + omic, rtol=1e-13, atol=1e-13)
    return ids, genetic, omic


def fit_exact(exe, panel, out, alpha, beta, env):
    inputs = panel / "inputs"
    cmd = [exe, "fit", "--cache", inputs/"cache", "--cache-backend", "operator",
           "--pheno", inputs/"y", "--trait", "trait", "--alpha", str(alpha), "--beta", str(beta),
           "--solver", "pcg", "--varcomp", "ai-reml", "--trace", "exact",
           "--memory-mb", "256", "--threads", "1", "--log-level", "warn", "--out", out]
    subprocess.run(cmd, env=env, check=True)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fsblup", type=Path)
    parser.add_argument("cpp", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--existing-panel", type=Path)
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True)
    exe = args.fsblup.resolve()
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    if args.existing_panel is None:
        panel = out / "published-panel"
        subprocess.run([sys.executable, args.cpp/"tools"/"v043_panel.py", exe, panel,
                        "--n", "10000"], check=True, env=env)
    else:
        panel = args.existing_panel.resolve()
    ids, genetic, omic = targets(panel)
    runs = {"FSBLUP_published_seed19":panel/"19-512-rounds",
            "FSBLUP_published_seed42":panel/"42-512-rounds"}
    for name, alpha, beta in [("FSBLUP_exact", .25, .75), ("G_only_exact", 0., 1.)]:
        runs[name] = fit_exact(exe, panel, out/name, alpha, beta, env)
    selected = ids[128:]
    with (out/"targets.tsv").open("w", newline="") as handle:
        w = csv.writer(handle, delimiter="\t", lineterminator="\n")
        w.writerow(["model","target","candidates","pearson","rmse","top_1pct_k",
                    "top_1pct_overlap_count","top_1pct_overlap_fraction"])
        for model, run in runs.items():
            result = {r["id"]:float(r["u"]) for r in rows(run/"predictions.tsv") if r["role"]=="candidate"}
            if set(result) != set(selected):
                raise ValueError("Candidate IDs differ")
            pred = np.array([result[key] for key in selected])
            top = math.ceil(.01 * len(pred))
            best = set(np.argsort(-pred, kind="stable")[:top])
            for name, t in [("published_total", genetic + omic), ("simulated_SNP_component", genetic),
                            ("independently_drawn_omics_component", omic)]:
                val = t[128:]
                overlap = len(best.intersection(np.argsort(-val, kind="stable")[:top]))
                w.writerow([model, name, len(pred), np.corrcoef(pred,val)[0,1],
                            np.sqrt(np.mean((pred-val)**2)),top,overlap,overlap/top])
    print((out/"targets.tsv").read_text(),end="")


if __name__ == "__main__":
    main()
