import csv, subprocess, sys, tempfile
from pathlib import Path

d = Path(__file__).parent / "v044"
with tempfile.TemporaryDirectory() as tmp:
    for method in ["ai-reml", "em-reml"]:
        for trace in ["exact", "hutchinson"]:
            for i, init in enumerate(
                [
                    [],
                    ["--init-vu", "1.8", "--init-ve", "1e-6"],
                    ["--init-vu", "1e-5", "--init-ve", ".14"],
                ]
            ):
                out = Path(tmp) / (method + trace + str(i))
                p = subprocess.run(
                    [
                        sys.argv[1],
                        "fit",
                        *[v for k in "AGO" for v in ("--" + k, d / "faces-K.tsv")],
                        "--pheno",
                        d / "faces-y.tsv",
                        "--id",
                        "id",
                        "--trait",
                        "y",
                        "--alpha",
                        "0",
                        "--beta",
                        "0",
                        "--varcomp",
                        method,
                        "--trace",
                        trace,
                        *init,
                        "--out",
                        out,
                    ],
                    capture_output=True,
                    text=True,
                )
                assert not p.returncode, p.stderr
                with (out / "model.tsv").open() as f:
                    m = next(csv.DictReader(f, delimiter="\t"))
                assert (
                    m["status"] == "residual-zero"
                    and float(m["Ve"]) == 0
                    and abs(float(m["contrast_loglik"]) - 3.6362147487) < 1e-7
                ), m
                with (out / "predictions.tsv").open() as f:
                    u = {
                        r["id"]: float(r["u"])
                        for r in csv.DictReader(f, delimiter="\t")
                    }
                assert (
                    abs(u["C1"] + 0.48992845) < 1e-6 and abs(u["C2"] - 0.0502514) < 1e-6
                )
