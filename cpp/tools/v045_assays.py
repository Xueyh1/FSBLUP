"""Independent raw-feature rescaling and fold-specific FPKM filtering checks."""

import argparse, subprocess
from pathlib import Path
import numpy as np
from v044_selection import read, table
from v044_audit import values


def run(exe, cmd, out, expect=0):
    p = subprocess.run(
        [str(v) for v in [exe, *cmd, "--out", out]], capture_output=True, text=True
    )
    (out.parent / (out.name + ".log")).write_text(p.stderr)
    assert (p.returncode == 0) == (expect == 0), p.stderr
    return p.stderr


p = argparse.ArgumentParser()
for k in ["exe", "before", "out"]:
    p.add_argument(k, type=Path)
a = p.parse_args()
d = a.out
d.mkdir()
src = a.before / "availability-19-environment"
ids = [r["ID"] for r in read(src / "P")[:64]]
for name in ("P", "S"):
    t = read(src / name)
    table(d / name, t[0], (r.values() for r in t[:64]))
labels = {r["ID"]: r["y"] for r in read(src / "final")}
train = ids[:12]
ref = ids[:32]
table(
    d / "ph",
    ["ID", "y", "ngen"],
    ((i, labels[i] if i in ref else "NA", int(i not in train)) for i in ids),
)
table(d / "held", ["ID", "y"], ((i, labels[i] if i in train else "NA") for i in ids))
raw = read(src / "O")[:32]
rh = list(raw[0])[1:]
mat = np.array([[float(r[k]) for k in rh] for r in raw])
table(d / "menu", ["alpha", "beta", "lambda"], [(0.4, 0.6, 1)])
results = []
for mode in ["generic", "fpkm"]:
    for scale in [1.0, 1.2, 1e-5] if mode == "generic" else [1.0]:
        feature = scale * mat
        rare = np.zeros(32)
        rare[0] = 10 * scale
        feature = np.column_stack((feature, rare))
        for count in (12, 32):
            op = d / f"O-{mode}-{scale}-{count}"
            table(
                op,
                ["ID", *rh, "rare"],
                ([i, *r] for i, r in zip(ids[:count], feature[:count])),
            )
            cache = d / (op.name + "-cache")
            run(
                a.exe,
                [
                    "prepare",
                    "--ped",
                    d / "P",
                    "--snp",
                    d / "S",
                    "--omics",
                    op,
                    "--omics-type",
                    mode,
                ],
                cache,
            )
            op.unlink()  # Both generic and FPKM caches must work when transported.
            stats = read(cache / "O.stats.tsv")
            if mode == "fpkm":
                assert int(stats[-1]["keep"]) == int(count == 12)
            common = [
                "fit",
                "--cache",
                cache,
                "--trait",
                "y",
                "--varcomp",
                "fixed",
                "--b-calibration",
                "match-moments",
                "--pd-policy",
                "nearPD",
            ]
            for be in ("dense", "operator"):
                dst = d / f"{mode}-{scale}-{count}-{be}"
                if count == 12:
                    opts = [
                        "--alpha",
                        0.4,
                        "--beta",
                        0.6,
                        "--lambda",
                        1,
                        "--pheno",
                        d / "held",
                    ]
                else:
                    opts = [
                        "--pheno",
                        d / "ph",
                        "--ngen",
                        0,
                        "--omics-availability",
                        "mask-validation-omics",
                        "--score-prediction",
                        "yhat",
                        "--metric",
                        "rmse",
                        "--weight-menu",
                        d / "menu",
                        "--write-cv-predictions",
                    ]
                run(a.exe, [*common, "--cache-backend", be, *opts], dst)
                if count == 32:
                    cv = read(next((dst / "cv_predictions").glob("*.tsv")))
                    ext = {
                        r["id"]: r
                        for r in read(d / f"{mode}-{scale}-12-{be}" / "predictions.tsv")
                    }
                    err = max(
                        abs(float(r[k]) - float(ext[r["id"]][k]))
                        for r in cv
                        for k in ["u", "yhat"]
                    )
                    order, pred = values(dst)
                    refp = values(d / f"{mode}-1.0-{count}-dense")[1]
                    cols = np.max(abs(pred - refp), axis=0)
                    assert err < 1e-8 and max(cols) < 1e-8, (mode, scale, be, err, cols)
                    results.append([mode, scale, be, err, *cols, stats[-1]["keep"]])
table(
    d / "summary.tsv",
    [
        "type",
        "generic_multiplier",
        "backend",
        "max_cv_error",
        "du_vs_dense_original",
        "dyhat_vs_dense_original",
        "rare_kept_full",
    ],
    results,
)
# Uninformative external O is irrelevant at alpha zero; fails on nonzero alpha.
src = a.before / "calibration"
t = read(src / "O-1p0")
table(d / "constant", t[0], ([list(r.values())[0], *[1.0] * (len(r) - 1)] for r in t))
for alpha in (0, 0.4):
    msg = run(
        a.exe,
        [
            "fit",
            "--A",
            src / "A",
            "--G",
            src / "G",
            "--O",
            d / "constant",
            "--pheno",
            src / "Y",
            "--id",
            "id",
            "--trait",
            "trait",
            "--alpha",
            alpha,
            "--beta",
            0.6,
            "--lambda",
            1,
            "--varcomp",
            "fixed",
            "--b-calibration",
            "match-moments",
        ],
        d / f"constant-{alpha}",
        int(alpha != 0),
    )
    if alpha:
        assert "unidentifiable BB000" in msg
