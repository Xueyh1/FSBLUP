"""Two-fold 15-weight search with increasing training size and SNP width."""

import argparse, os, subprocess, time
from pathlib import Path
from v043_panel import inputs, read, save, tab

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("exe", type=Path)
p.add_argument("out", type=Path)
a = p.parse_args()
a.out.mkdir()
rows = []
for n, m in [(600, 128), (1800, 384), (4800, 768)]:
    d = a.out / f"{n}-{m}"
    inputs(d, n, m, 16)
    truth = read(d / "truth")
    nt = n * 3 // 4
    tab(
        d / "y",
        ["ID", "trait"],
        ((r["ID"], r["phenotype"] if i < nt else "NA") for i, r in enumerate(truth)),
    )
    tab(
        d / "folds",
        ["repeat", "fold", "id"],
        ((1, 1 + i % 2, r["ID"]) for i, r in enumerate(truth[:nt])),
    )
    cmd = [
        a.exe,
        "prepare",
        "--ped",
        d / "ped",
        "--snp",
        d / "snp",
        "--omics",
        d / "omics",
        "--snp-format",
        "2bit",
        "--out",
        d / "cache",
    ]
    subprocess.run(list(map(str, cmd)), check=True, capture_output=True)
    baseline = None
    for rep in range(4):
        dest = d / f"fit{rep}"
        start = time.monotonic()
        res = subprocess.run(
            list(
                map(
                    str,
                    [
                        a.exe,
                        "fit",
                        "--cache",
                        d / "cache",
                        "--cache-backend",
                        "operator",
                        "--cache-storage",
                        "resident",
                        "--pheno",
                        d / "y",
                        "--trait",
                        "trait",
                        "--folds-file",
                        d / "folds",
                        "--metric",
                        "rmse",
                        "--score-prediction",
                        "yhat",
                        "--strict-simplex",
                        "--search-policy",
                        "grid",
                        "--varcomp",
                        "fixed",
                        "--lambda",
                        1,
                        "--memory-mb",
                        512,
                        "--threads",
                        4,
                        "--out",
                        dest,
                    ],
                )
            ),
            capture_output=True,
            text=True,
        )
        (d / f"fit{rep}.log").write_text(res.stderr)
        assert res.returncode == 0, res.stderr
        t = read(dest / "tuning.tsv")[0]
        s = read(dest / "cv_pcg_summary.tsv") + read(dest / "pcg_summary.tsv")
        rt = read(dest / "runtime.tsv")[0]
        io = read(dest / "cache_usage.tsv")[0]
        pred = read(dest / "predictions.tsv")
        assert [r["id"] for r in pred] == [r["ID"] for r in truth] and int(
            t["candidates_scored"]
        ) == 15
        if rep:
            assert pred == baseline
        else:
            baseline = pred
        rows.append(
            dict(
                N=n,
                SNP=m,
                reference=nt,
                rep=rep,
                warmup=int(rep == 0),
                wall=time.monotonic() - start,
                rss=rt["peak_rss_kib"],
                threads=rt["threads"],
                cpu=",".join(map(str, sorted(os.sched_getaffinity(0)))),
                scored=t["candidates_scored"],
                folds=t["folds_completed"],
                alpha=t["selected_alpha"],
                beta=t["selected_beta"],
                rhs=sum(int(r["rhs"]) for r in s),
                matvec=sum(int(r["matvec"]) for r in s),
                probes=sum(int(r["probes"]) for r in s),
                residual=max(float(r["max_true_residual_over_tolerance"]) for r in s),
                feature_B=io["feature_bytes"],
            )
        )
    save(a.out / "samples.tsv", rows)
