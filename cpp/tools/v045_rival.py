"""Two interior maxima, starting at the inferior one. Compare both candidate IDs."""

import argparse, subprocess
from pathlib import Path
import numpy as np
from scipy.linalg import null_space
from scipy.optimize import brentq
from v044_selection import read, table

p = argparse.ArgumentParser()
for v in ("old", "exe", "out"):
    p.add_argument(v, type=Path)
a = p.parse_args()
a.out.mkdir()
data = Path(__file__).resolve().parents[1] / "tests/v045"
h = np.diag(np.loadtxt(data / "rival-K.tsv", skiprows=1)[:, 1:]) + 1e-6
y = np.loadtxt(data / "rival-y.tsv", skiprows=1)[:, 1]
n = len(y)
q = null_space(np.ones((1, n)))
d, V = np.linalg.eigh(q.T @ np.diag(h) @ q)
en = (V.T @ q.T @ y) ** 2


def slope(t):
    v = 1 / (d + t)
    return len(d) * (en @ (v * v)) / (en @ v) - sum(v)


grid = np.r_[0.0, np.geomspace(1e-13, 1e7, 2000)]
roots = [
    brentq(slope, lo, hi, xtol=1e-16)
    for lo, hi in zip(grid, grid[1:])
    if slope(lo) * slope(hi) < 0
]
K = np.diag(np.r_[h, 1.0, 1.0])
ids = [f"T{i}" for i in range(n)] + ["C1", "C2"]
for i, j in [(n, 9), (n + 1, 4)]:
    K[i, j] = K[j, i] = 0.3 * np.sqrt(h[j])
raw = K - 1e-6 * np.eye(n + 2)
np.linalg.cholesky(raw)
table(a.out / "K", ["id", *ids], ([i, *r] for i, r in zip(ids, raw)))
table(a.out / "Y", ["id", "y"], zip(ids, [*y, "NA", "NA"]))
oracle = []
for t in [0, *roots, np.inf]:
    g, e = (
        (0.0, np.mean(en))
        if np.isinf(t)
        else (np.mean(en / (d + t)), np.mean(en / (d + t)) * t)
    )
    v = g * d + e
    ell = -0.5 * sum(np.log(v) + en / v)
    vi = 1 / (g * h + e)
    b = vi @ y / vi.sum()
    u = g * K[:, :n] @ ((y - b) * vi)
    oracle.append((t, g, e, ell, b, u))
best = max(oracle, key=lambda r: r[3])
table(
    a.out / "stationary.tsv",
    ["ratio", "Vu", "Ve", "ell", "intercept", "C1", "C2"],
    ([*r[:5], *r[-1][-2:]] for r in oracle),
)
rows = []
diff = []
for tag, exe in [("before", a.old), ("after", a.exe)]:
    for estimator in ["ai-reml", "em-reml"]:
        for trace in ["exact", "hutchinson"]:
            out = a.out / f"{tag}-{estimator}-{trace}"
            cmd = [
                exe,
                "fit",
                *[v for c in "AGO" for v in ("--" + c, a.out / "K")],
                "--pheno",
                a.out / "Y",
                "--id",
                "id",
                "--trait",
                "y",
                "--alpha",
                0,
                "--beta",
                0,
                "--trace",
                trace,
                "--varcomp",
                estimator,
                "--init-vu",
                0.3919583344689803,
                "--init-ve",
                0.5720272130908765,
                "--out",
                out,
            ]
            res = subprocess.run(list(map(str, cmd)), capture_output=True, text=True)
            (a.out / (out.name + ".log")).write_text(res.stderr)
            assert not res.returncode, res.stderr
            m = read(out / "model.tsv")[0]
            pred = read(out / "predictions.tsv")
            assert [r["id"] for r in pred] == ids
            u = np.array([float(r["u"]) for r in pred])
            ph = np.array([float(r["yhat"]) for r in pred])
            du = u - best[-1]
            dy = ph - best[-1] - best[4]
            rows.append(
                [
                    tag,
                    estimator,
                    trace,
                    m["contrast_loglik"],
                    float(m["contrast_loglik"]) - best[3],
                    *u[-2:],
                    max(abs(du)),
                    max(abs(dy)),
                ]
            )
            diff.extend(
                [[tag, estimator, trace, i, v, w] for i, v, w in zip(ids, du, dy)]
            )
            if tag == "after":
                assert max(abs(du)) < 1e-6 and abs(rows[-1][4]) < 1e-7
table(
    a.out / "results.tsv",
    ["version", "estimator", "trace", "ell", "dell", "C1", "C2", "max_du", "max_dyhat"],
    rows,
)
table(
    a.out / "per_id.tsv", ["version", "estimator", "trace", "id", "du", "dyhat"], diff
)
