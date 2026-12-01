"""Replay two diagnostic regressions on the first-stage and final binaries."""

import argparse
import json
import runpy
import sys
from pathlib import Path
import numpy as np
from v044_selection import read, table
from v046_profile_audit import check_se, matrices, run

p = argparse.ArgumentParser()
for key in ("initial", "final", "audit", "out"):
    p.add_argument(key, type=Path)
args = p.parse_args()
args.out.mkdir()
data = args.audit
grm, omic = matrices(data)
ys = read(data / "y")
ids = [r["ID"] for r in ys]
yy = np.array([np.nan if r["trait"] == "NA" else float(r["trait"]) for r in ys])
refs = np.where(np.isfinite(yy))[0]
labels = np.array([int(r["fold"]) for r in read(data / "fold-73")])
rows = []
errors = []
for tag, exe in [("initial", args.initial), ("final", args.final)]:
    root = args.out / tag
    root.mkdir()
    sys.argv = [sys.argv[0], str(exe.resolve())]
    runpy.run_path(str(Path(__file__).resolve().parents[1] / "tests/check.py"))["run"](
        root
    )
    f = root / "full_fallback"
    ranking = read(f / "search.tsv")
    pair = read(f / "paired_cv.tsv")[0]
    result = next(
        r
        for r in ranking
        if r["alpha"] == pair["competitor_alpha"]
        and r["beta"] == pair["competitor_beta"]
    )
    rows.append(
        [
            tag,
            pair["selected_alpha"],
            pair["selected_beta"],
            pair["competitor_alpha"],
            pair["competitor_beta"],
            result["full_status"],
        ]
    )
    if tag == "final":
        assert result["full_status"] != "rejected"
    command = json.loads(
        (data / "fold73-seed19-budget128-resident.command.json").read_text()
    )
    fit = root / "cv"
    proc = run(exe.resolve(), command[1:-2], fit)
    assert not proc.returncode, proc.stderr
    sub = root / "se"
    sub.mkdir()
    estimator = [
        "--trace",
        "hutchinson",
        "--probe-seed",
        19,
        "--slq-depth",
        48,
        "--mc-tol",
        ".8",
        "--reml-tol",
        "1e-7",
        "--slq-tol",
        "1e-5",
    ]
    errors.extend(
        [
            [tag, *r]
            for r in check_se(
                exe.resolve(), fit, estimator, sub, ids, refs, labels, yy, grm, omic, 19
            )
        ]
    )
table(
    args.out / "fallback.tsv",
    [
        "version",
        "selected_a",
        "selected_b",
        "competitor_a",
        "competitor_b",
        "competitor_full_status",
    ],
    rows,
)
table(
    args.out / "terminal-se.tsv",
    [
        "version",
        "run",
        "fold",
        "estimate",
        "n",
        "reported",
        "independent",
        "absolute_error",
    ],
    errors,
)
