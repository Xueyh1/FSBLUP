"""Public fit against the independent stationary-ratio reference and candidate order."""

import csv, subprocess, sys, tempfile
from pathlib import Path

data = Path(__file__).parent / "v045"
with tempfile.TemporaryDirectory() as temp:
    for method in ("ai-reml", "em-reml"):
        for trace in ("exact", "hutchinson"):
            for tag, init in enumerate(
                [
                    [],
                    ["--init-vu", "1", "--init-ve", "1e-11"],
                    ["--init-vu", "1e-6", "--init-ve", ".1"],
                ]
            ):
                out = Path(temp) / f"{method}-{trace}-{tag}"
                cmd = [
                    sys.argv[1],
                    "fit",
                    *[v for k in "AGO" for v in ("--" + k, data / "K.tsv")],
                    "--pheno",
                    data / "Y.tsv",
                    "--trait",
                    "Y",
                    "--alpha",
                    0,
                    "--beta",
                    0,
                    "--trace",
                    trace,
                    "--varcomp",
                    method,
                    *init,
                    "--out",
                    out,
                ]
                proc = subprocess.run(
                    list(map(str, cmd)), capture_output=True, text=True
                )
                assert proc.returncode == 0, proc.stderr
                with (out / "model.tsv").open() as f:
                    m = next(csv.DictReader(f, delimiter="\t"))
                assert abs(float(m["contrast_loglik"]) - 8.8050441717) < 1e-7, m
                assert (
                    abs(float(m["Vu"]) - 5.8900438) < 2e-5
                    and abs(float(m["Ve"]) - 0.00095850947) < 1e-8
                ), m
                with (out / "predictions.tsv").open() as f:
                    u = {
                        r["id"]: float(r["u"])
                        for r in csv.DictReader(f, delimiter="\t")
                    }
                assert (
                    abs(u["C1"] - 0.39700740) < 1e-5
                    and abs(u["C2"] - 1.74236598) < 1e-5
                )

# A second SPD profile has two interior maxima. Starting at the inferior
# stationary point must not bypass the cached global spectrum at convergence.
with tempfile.TemporaryDirectory() as tmp:
    for trace in ("hutchinson", "exact"):
        for method in ("ai-reml", "em-reml"):
            out = Path(tmp) / (trace + method)
            cmd = [
                sys.argv[1],
                "fit",
                *[v for k in "AGO" for v in ("--" + k, data / "rival-K.tsv")],
                "--pheno",
                data / "rival-y.tsv",
                "--trait",
                "y",
                "--id",
                "id",
                "--alpha",
                0,
                "--beta",
                0,
                "--trace",
                trace,
                "--varcomp",
                method,
                "--init-vu",
                0.3919583344689803,
                "--init-ve",
                0.5720272130908765,
                "--out",
                out,
            ]
            res = subprocess.run(list(map(str, cmd)), capture_output=True, text=True)
            assert res.returncode == 0, res.stderr
            with (out / "model.tsv").open() as f:
                m = next(csv.DictReader(f, delimiter="\t"))
            assert (
                abs(float(m["contrast_loglik"]) + 4.238220700353391) < 1e-7
                and abs(float(m["Vu"]) - 34.82412644) < 1e-5
            ), m
