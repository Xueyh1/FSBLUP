"""Interleave old/new one-thread solves of exactly the same strict SPD fixture."""

import argparse
from pathlib import Path
from v044_audit import run
from v044_selection import read
from v043_panel import save

p = argparse.ArgumentParser()
for k in ["old", "exe", "fixture", "out"]:
    p.add_argument(k, type=Path)
a = p.parse_args()
a.out.mkdir()
stats = []
for m in ["ai-reml", "em-reml"]:
    for rep in range(6):
        for name, exe in (
            [("old", a.old), ("new", a.exe)]
            if rep % 2 == 0
            else [("new", a.exe), ("old", a.old)]
        ):
            d = a.out / f"{name}-{m}-{rep}"
            run(
                exe,
                [
                    "fit",
                    *[v for k in "AGO" for v in ("--" + k, a.fixture / "K.tsv")],
                    "--pheno",
                    a.fixture / "Y.tsv",
                    "--trait",
                    "Y",
                    "--alpha",
                    0,
                    "--beta",
                    0,
                    "--pd-policy",
                    "strict",
                    "--threads",
                    1,
                    "--varcomp",
                    m,
                    "--trace",
                    "hutchinson",
                ],
                d,
            )
            q = read(d / "pcg_summary.tsv")[0]
            t = read(d / "runtime.tsv")[0]
            z = read(d / "model.tsv")[0]
            stats.append(
                dict(
                    method=m,
                    version=name,
                    rep=rep,
                    warmup=int(rep == 0),
                    lik=z["contrast_loglik"],
                    status=z["status"],
                    rhs=q["rhs"],
                    matvec=q["matvec"],
                    probes=q["probes"],
                    wall=t["wall_seconds"],
                    rss=t["peak_rss_kib"],
                    comparison_s=q["likelihood_comparison_s"],
                )
            )
save(a.out / "samples.tsv", stats)
