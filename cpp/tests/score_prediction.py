import csv, sys, subprocess, tempfile
from pathlib import Path


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


d = Path(__file__).parent / "data"
with tempfile.TemporaryDirectory() as work:
    root = Path(work)
    rows = read(d / "pheno.tsv")
    for shift in (0, 100):
        for missing in (False, True):
            out = root / f"{shift}-{missing}"
            with (root / "y").open("w") as f:
                print("ID", "y", "z", "year", sep="\t", file=f)
                for i, r in enumerate(rows):
                    y = float(r["trait"]) + shift if r["trait"] != "NA" else "NA"
                    print(
                        r["ID"],
                        y,
                        "NA" if missing and i % 3 else y,
                        int(i % 3 == 0),
                        sep="\t",
                        file=f,
                    )
            proc = subprocess.run(
                [
                    sys.argv[1],
                    "fit",
                    *[v for c in "AGO" for v in ("--" + c, d / (c + ".tsv"))],
                    "--pheno",
                    root / "y",
                    "--trait",
                    "y",
                    "--score-col",
                    "z",
                    "--score-prediction",
                    "yhat",
                    "--year",
                    "0",
                    "--metric",
                    "rmse",
                    "--strict-simplex",
                    "--search-policy",
                    "grid",
                    "--varcomp",
                    "fixed",
                    "--lambda",
                    "1",
                    "--out",
                    out,
                ],
                capture_output=True,
                text=True,
            )
            assert not proc.returncode, proc.stderr
            t = read(out / "tuning.tsv")[0]
            s = read(out / "search.tsv")
            if not shift and not missing:
                ref = t
                points = s
            assert (
                t["score_prediction"] == "yhat"
                and t["score_col"] == "z"
                and t["selected_alpha"] == ref["selected_alpha"]
                and t["selected_beta"] == ref["selected_beta"]
            )
            assert (
                max(abs(float(x["mean"]) - float(y["mean"])) for x, y in zip(s, points))
                < 1e-9
            )
