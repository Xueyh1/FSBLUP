"""Compare deployment-matched built-in CV to two independently prepared folds."""

import csv, subprocess, sys, tempfile, math
from pathlib import Path

exe = Path(sys.argv[1])
data = Path(__file__).parent / "data"


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def table(p, h, rs):
    with p.open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(h)
        w.writerows(rs)


def run(cmd, out):
    r = subprocess.run(
        list(map(str, [exe, *cmd, "--out", out])), text=True, capture_output=True
    )
    assert r.returncode == 0, r.stderr


with tempfile.TemporaryDirectory() as tmp:
    d = Path(tmp)
    ys = read(data / "pheno.tsv")
    obs = [v for v in ys if v["trait"] != "NA"]
    train = {r["ID"] for r in obs[:12]}
    ref = {r["ID"] for r in obs}
    oo = read(data / "omics.tsv")
    for tag, keys in [("training", train), ("history", ref)]:
        table(d / tag, list(oo[0]), (r.values() for r in oo if r["ID"] in keys))
        run(
            [
                "prepare",
                "--ped",
                data / "ped.tsv",
                "--snp",
                data / "snp.tsv",
                "--omics",
                d / tag,
            ],
            d / ("c" + tag),
        )
    table(
        d / "all",
        ["ID", "y", "ngen"],
        ((r["ID"], r["trait"], int(r["ID"] not in train)) for r in ys),
    )
    table(
        d / "held",
        ["ID", "y"],
        ((r["ID"], r["trait"] if r["ID"] in train else "NA") for r in ys),
    )
    table(
        d / "menu",
        ["alpha", "beta", "lambda"],
        [(0.25, 0.5, 1), (0, 1, 1), (0, 0, 1), (0.25, 0, 1)],
    )
    for method in ("legacy-bb000", "match-moments"):
        for backend in ("operator", "dense"):
            base = [
                "fit",
                "--pd-policy",
                "nearPD",
                "--cache-backend",
                backend,
                "--trait",
                "y",
                "--varcomp",
                "fixed",
                "--b-calibration",
                method,
            ]
            dest = d / (method + backend)
            run(
                [
                    *base,
                    "--cache",
                    d / "chistory",
                    "--pheno",
                    d / "all",
                    "--ngen",
                    0,
                    "--weight-menu",
                    d / "menu",
                    "--score-prediction",
                    "yhat",
                    "--metric",
                    "rmse",
                    "--omics-availability",
                    "mask-validation-omics",
                    "--write-cv-predictions",
                ],
                dest,
            )
            t = read(dest / "tuning.tsv")[0]
            assert (
                t["candidates_scored"] == "3"
                and t["b_calibration"] == method
                and t["omics_availability"] == "mask-validation-omics"
            ), (t, read(dest / "search.tsv"))
            for r in read(dest / "search.tsv"):
                a, b = r["alpha"], r["beta"]
                o = d / (dest.name + a + b)
                run(
                    [
                        *base,
                        "--cache",
                        d / "ctraining",
                        "--pheno",
                        d / "held",
                        "--lambda",
                        1,
                        "--alpha",
                        a,
                        "--beta",
                        b,
                    ],
                    o,
                )
                pred = {r["id"]: r for r in read(o / "predictions.tsv")}
                for v in read(dest / "cv_predictions" / f"{a}_{b}_1_r1f1.tsv"):
                    for k in ["u", "yhat"]:
                        assert abs(float(v[k]) - float(pred[v["id"]][k])) < 4e-8, (
                            method,
                            backend,
                            k,
                        )
                if a != "0":
                    c = read(o / "b_calibration.tsv")[0]
                    assert c["method"] == method and c["applied"] == "1"
                    if method == "match-moments":
                        for k in ["all", "diag"]:
                            assert (
                                abs(
                                    float(c["after_" + k + "_mean"])
                                    - float(c["g_" + k + "_mean"])
                                )
                                < 1e-12
                            )
