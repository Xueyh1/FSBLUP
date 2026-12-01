"""Verify capped deployment attempts, cancellation and failed-output semantics."""

from pathlib import Path
import csv
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1])
d = Path(__file__).parent / "v045"


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


with tempfile.TemporaryDirectory() as tmp:
    for case, extra, ok in [
        ("strict", [], True),
        ("retry", ["--final-fit-policy", "retry", "--final-probe-budget", "64"], True),
        ("rhs", ["--final-fit-policy", "retry", "--final-rhs-budget", "0"], False),
        ("mv", ["--final-fit-policy", "retry", "--final-matvec-budget", "1"], False),
        (
            "deadline",
            ["--final-fit-policy", "retry", "--final-seconds", "1e-12"],
            False,
        ),
        ("probes", ["--final-fit-policy", "retry", "--final-probe-budget", "1"], False),
    ]:
        out = Path(tmp) / case
        args = [
            exe,
            "fit",
            *[v for c in "AGO" for v in ("--" + c, d / "K.tsv")],
            "--pheno",
            d / "Y.tsv",
            "--trait",
            "Y",
            "--alpha",
            "0",
            "--beta",
            "0",
            "--trace",
            "hutchinson",
            *extra,
            "--out",
            out,
        ]
        r = subprocess.run(list(map(str, args)), capture_output=True, text=True)
        assert (r.returncode == 0) == ok, (case, r.stderr)
        row = read(out / "deployment.tsv")[0]
        hist = read(out / "final_attempts.tsv")
        assert row["full_kernel_certified"] == "1" and int(
            row["prediction_validated"]
        ) == int(ok)
        assert (out / "predictions.tsv").exists() == ok
        assert sum(int(x["RHS"]) for x in hist) == int(row["final_RHS"])
        assert sum(int(x["matvec_including_cross"]) for x in hist) == int(
            row["final_matvec_including_cross"]
        )
        for key in ["RHS", "matvec", "probe"]:
            lim = row["final_" + key + "_budget"]
            actual = {
                "RHS": "final_RHS",
                "matvec": "final_matvec_including_cross",
                "probe": "final_probes",
            }[key]
            assert lim == "unlimited" or int(row[actual]) <= int(lim)
        if not ok:
            assert (
                hist[-1]["failure_kind"] == "resource_limit"
                and (out / "failure.txt").exists()
            )
        if ok:
            m = read(out / "model.tsv")[0]
            assert abs(float(m["contrast_loglik"]) - 8.8050441717) < 1e-7
    # A global refusal from either CV worker must abort the entire search.
    # It may not be translated into a bad weight and followed by a successful fit.
    out = Path(tmp) / "whole-cv"
    cmd = [
        exe,
        "fit",
        *[v for c in "AGO" for v in ("--" + c, d / "K.tsv")],
        "--pheno",
        d / "Y.tsv",
        "--trait",
        "Y",
        "--folds",
        "2",
        "--repeats",
        "1",
        "--trace",
        "hutchinson",
        "--parallel",
        "weights",
        "--threads",
        "2",
        "--total-matvec-budget",
        "1",
        "--out",
        out,
    ]
    r = subprocess.run(list(map(str, cmd)), capture_output=True, text=True)
    assert (
        r.returncode
        and (out / "failure.txt").exists()
        and not (out / "predictions.tsv").exists()
    ), r.stderr
    ledger = read(out / "algorithm_budget.tsv")[0]
    assert (
        ledger["stage"] == "cv"
        and ledger["prediction_validated"] == "0"
        and int(ledger["matvec_including_cross"]) <= 1
    )
    # Explicit deployment precision is used without changing the CV solver.
    out = Path(tmp) / "precision"
    cmd = [
        exe,
        "fit",
        *[v for c in "AGO" for v in ("--" + c, d / "K.tsv")],
        "--pheno",
        d / "Y.tsv",
        "--trait",
        "Y",
        "--alpha",
        "0",
        "--beta",
        "0",
        "--trace",
        "hutchinson",
        "--final-fit-policy",
        "retry",
        "--final-reml-maxiter",
        "80",
        "--final-reml-tol",
        "1e-9",
        "--final-mc-tol",
        ".01",
        "--final-pcg-rtol",
        "1e-12",
        "--final-slq-depth",
        "20",
        "--out",
        out,
    ]
    r = subprocess.run(list(map(str, cmd)), capture_output=True, text=True)
    assert not r.returncode, r.stderr
    a = read(out / "final_attempts.tsv")[0]
    assert (a["reml_maxiter"], a["slq_depth"]) == ("80", "20")
    assert (
        float(a["pcg_rtol"]) == 1e-12
        and float(a["mc_tol"]) == 0.01
        and float(a["reml_tol"]) == 1e-9
    )
    assert (
        float(a["max_checked_true_residual_norm"]) >= 0
        and int(a["variance_estimated"]) == 1
    )
