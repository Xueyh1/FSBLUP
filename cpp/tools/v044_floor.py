"""Exercise an operator above the dense certificate limit, with and without probe precision."""

import argparse, subprocess
from pathlib import Path
import numpy as np
from v044_selection import read, table

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("exe", type=Path)
p.add_argument("out", type=Path)
args = p.parse_args()
d = args.out
d.mkdir()
n = 80
spectrum = np.repeat([0.002, 0.01, 0.1, 1, 5, 10, 20, 100], 10)
results = []
for rotate in (False, True):
    rng = np.random.default_rng(399)
    rotation = np.linalg.qr(rng.normal(size=(n, n)))[0] if rotate else np.eye(n)
    kernel = rotation @ np.diag(spectrum) @ rotation.T
    y = rotation[:, -1] - rotation[:, -11]
    kfile, pheno = d / f"k{int(rotate)}", d / f"y{int(rotate)}"
    table(kfile, ["id", *range(n)], ([i, *r] for i, r in enumerate(kernel)))
    table(pheno, ["id", "y"], enumerate(y))
    contrast = np.linalg.qr(np.ones((n, 1)), mode="complete")[0][:, 1:]
    evec, axes = np.linalg.eigh(contrast.T @ (kernel + 1e-6 * np.eye(n)) @ contrast)
    energy = (axes.T @ contrast.T @ y) ** 2
    oracle = np.mean(energy / evec)
    ref = -0.5 * np.sum(np.log(oracle * evec) + energy / (oracle * evec))
    for method in ("ai-reml", "em-reml"):
        out = d / f"{int(rotate)}-{method}"
        opt = ["--probes", 2, "--max-probes", 2, "--mc-tol", 1e-6] if rotate else []
        args_cli = [
            "fit",
            *[v for c in "AGO" for v in ("--" + c, kfile)],
            "--pheno",
            pheno,
            "--id",
            "id",
            "--trait",
            "y",
            "--alpha",
            0,
            "--beta",
            0,
            "--varcomp",
            method,
            "--trace",
            "hutchinson",
            "--init-vu",
            1,
            "--init-ve",
            1e-12,
            *opt,
            "--out",
            out,
        ]
        proc = subprocess.run(
            [str(x) for x in [args.exe, *args_cli]], capture_output=True, text=True
        )
        (d / (out.name + ".stderr")).write_text(proc.stderr)
        if rotate:
            status = (out / "failure.txt").read_text().strip()
            assert proc.returncode and "probe budget exhausted" in status
            results.append(
                [rotate, method, proc.returncode, status, "NA", ref, "NA", "NA", "NA"]
            )
        else:
            assert not proc.returncode, proc.stderr
            m = read(out / "model.tsv")[0]
            assert m["status"] == "approx-residual-floor" and float(m["Ve"]) > 0
            delta = float(m["contrast_loglik"]) - ref
            assert abs(delta) < 1e-4
            step = next(
                r
                for r in read(out / "reml_trace.tsv")
                if r["status"] == "positive-floor-sensitivity"
            )
            results.append(
                [
                    rotate,
                    method,
                    proc.returncode,
                    m["status"],
                    m["Ve"],
                    ref,
                    delta,
                    step["paired_face_gain"],
                    step["paired_se"],
                ]
            )
table(
    d / "summary.tsv",
    [
        "rotated",
        "method",
        "exit",
        "status",
        "Ve",
        "independent_zero_ell",
        "ell_minus_zero",
        "half_floor_gain",
        "half_floor_se",
    ],
    results,
)
