"""Paired CLI check of trait-unit and intercept translations in a screened search."""

import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
from v044_selection import read, table

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("exe", type=Path)
p.add_argument("cohort", type=Path)
p.add_argument("out", type=Path)
a = p.parse_args()
a.out.mkdir()
raw = read(a.cohort / "y")
report = []
for tag, scale, shift in [
    ("base", 1.0, 0.0),
    ("large", 1000.0, 0.0),
    ("small", 0.001, 0.0),
    ("shift", 1.0, 100.0),
]:
    ph = a.out / (tag + ".pheno")
    table(
        ph,
        list(raw[0]),
        (
            (
                r["ID"],
                r["trait"] if r["trait"] == "NA" else float(r["trait"]) * scale + shift,
                *list(r.values())[2:],
            )
            for r in raw
        ),
    )
    dest = a.out / tag
    cmd = [
        a.exe,
        "fit",
        "--cache",
        a.cohort / "cache",
        "--pheno",
        ph,
        "--trait",
        "trait",
        "--folds-file",
        a.cohort / "fold-73",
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
        1,
        "--cache-storage",
        "resident",
        "--cache-backend",
        "operator",
        "--trace",
        "hutchinson",
        "--probe-solver",
        "lanczos",
        "--probe-seed",
        19,
        "--trace-rank",
        12,
        "--slq-depth",
        24,
        "--slq-tol",
        0.005,
        "--mc-tol",
        0.45,
        "--reml-tol",
        1e-6,
        "--pcg-rtol",
        1e-9,
        "--probes",
        4,
        "--refine-probes",
        16,
        "--refine-budget",
        160,
        "--refine-top",
        5,
        "--refine-gap",
        0.02,
        "--out",
        dest,
    ]
    (a.out / (tag + ".command.json")).write_text(json.dumps(list(map(str, cmd))) + "\n")
    proc = subprocess.run(list(map(str, cmd)), capture_output=True, text=True)
    (a.out / (tag + ".exit")).write_text(str(proc.returncode) + "\n")
    (a.out / (tag + ".stderr")).write_text(proc.stderr)
    assert proc.returncode == 0, proc.stderr
    t = read(dest / "tuning.tsv")[0]
    scr = read(dest / "screening.tsv")
    pred = read(dest / "predictions.tsv")
    selection = (t["selected_alpha"], t["selected_beta"])
    fine = {
        (r["alpha"], r["beta"]): float(r["review_score"]) / scale
        for r in scr
        if r["review_status"] == "reviewed"
    }
    u = np.array([float(r["u"]) for r in pred]) / scale
    y = (np.array([float(r["yhat"]) for r in pred]) - shift) / scale
    if tag == "base":
        ref = (selection, fine, u, y, [r["id"] for r in pred])
    assert ref[4] == [r["id"] for r in pred]
    assert selection == ref[0] and fine.keys() == ref[1].keys()
    ds = max(abs(v - ref[1][k]) for k, v in fine.items())
    du = max(abs(u - ref[2]))
    dy = max(abs(y - ref[3]))
    report.append([tag, scale, shift, *selection, len(fine), ds, du, dy])
    table(
        a.out / "summary.tsv",
        [
            "case",
            "scale",
            "shift",
            "alpha",
            "beta",
            "reviewed",
            "normalized_score_difference",
            "normalized_du",
            "normalized_dyhat",
        ],
        report,
    )
    assert max(ds, du, dy) < 2e-7, report[-1]
