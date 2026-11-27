import csv, subprocess, tempfile, sys
from pathlib import Path


def table(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def run(command, args, dest):
    p = subprocess.run(
        [sys.argv[1], command, *args, "--out", dest], capture_output=True, text=True
    )
    assert not p.returncode, p.stderr


with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    d = Path(__file__).parent / "data"
    rows = table(d / "snp.tsv")
    for idx, which in enumerate(["original", "all", "partial"]):
        snp = root / which
        with snp.open("w") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(rows[0])
            for i, r in enumerate(rows):
                calls = [
                    int(float(x)) if x not in ("NA", "") else -9
                    for x in list(r.values())[1:]
                ]
                w.writerow(
                    [
                        list(r.values())[0],
                        *[
                            (
                                -9
                                if (i + j) % 7 == 0 or v == -9
                                else (
                                    2 - v
                                    if which == "all" or (which == "partial" and j % 2)
                                    else v
                                )
                            )
                            for j, v in enumerate(calls)
                        ],
                    ]
                )
        args = [
            "--grm-method",
            "vanraden-observed",
            "--ped",
            d / "ped.tsv",
            "--snp",
            snp,
            "--omics",
            d / "omics.tsv",
        ]
        built = root / f"b{idx}"
        run("build", args, built)
        matrix = table(built / "G.tsv")
        if not idx:
            ref = matrix
        assert all(
            abs(float(x[k]) - float(y[k])) < 1e-12
            for x, y in zip(ref, matrix)
            for k in x
            if k != "ID"
        )
        for fmt in ["f64", "2bit"]:
            cache = root / f"{idx}{fmt}"
            run("prepare", args + ["--snp-format", fmt], cache)
            for be in ["operator", "dense"]:
                out = root / f"{idx}{fmt}{be}"
                run(
                    "fit",
                    [
                        "--cache",
                        cache,
                        "--cache-backend",
                        be,
                        "--pheno",
                        d / "pheno.tsv",
                        "--trait",
                        "trait",
                        "--alpha",
                        "0",
                        "--beta",
                        ".65",
                        "--lambda",
                        "1",
                        "--varcomp",
                        "fixed",
                    ],
                    out,
                )
                pred = table(out / "predictions.tsv")
                if not idx and fmt == "f64" and be == "operator":
                    base = pred
                assert (
                    max(
                        abs(float(x[k]) - float(y[k]))
                        for x, y in zip(base, pred)
                        for k in ["u", "yhat"]
                    )
                    < 1e-9
                )
