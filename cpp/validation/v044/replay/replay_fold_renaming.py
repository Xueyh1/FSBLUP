"""Audit 0.4.3 stochastic retry reproducibility under a pure two-fold renumbering.

The data generation matches the repository's public v043_panel.py 768-animal
benchmark. Biological membership, feature ordering, labels, probe seed and
fixed grid are unchanged between the two numbering conventions.
"""
import argparse
import csv
import os
from pathlib import Path
import subprocess

import numpy as np


def table(path, header, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def make_cohort(root):
    rng = np.random.default_rng(743)
    n, m, h = 768, 32, 8
    ids = [f"g{i:05d}" for i in range(n)]
    x = rng.binomial(2,.37,size=(n,m))
    z = rng.normal(size=(n,h))
    u = .85*((x-.74) @ rng.normal(size=m))/np.sqrt(.4662*m) + .5*(z@rng.normal(size=h))/np.sqrt(h)
    y = u + rng.normal(size=n)*.8
    table(root/"ped.tsv", ["ID","Sire","Dam"], ((key,0,0) for key in ids))
    for name, data in [("snp",x),("omics",z)]:
        table(root/f"{name}.tsv",["ID", *[f"f{j}" for j in range(data.shape[1])]],
              ([key,*row] for key,row in zip(ids,data)))
    table(root/"y.tsv",["ID","trait"],((key,y[i] if i<128 else "NA") for i,key in enumerate(ids)))
    for reverse in (False,True):
        groups = [2-(i%2) if reverse else 1+(i%2) for i in range(128)]
        table(root/f"folds{int(reverse)}.tsv",["repeat","fold","id"],
              ((1, label, key) for label,key in zip(groups,ids[:128])))
    return ids, u


def call(command, log):
    result = subprocess.run(list(map(str,command)),capture_output=True,text=True,
                            env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1"))
    log.write_text(result.stderr)
    if result.returncode: raise RuntimeError(result.stderr)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("binary",type=Path)
    cli.add_argument("new_output",type=Path)
    args = cli.parse_args()
    exe, d = args.binary.resolve(), args.new_output.resolve()
    d.mkdir(parents=True,exist_ok=False)
    ids, u = make_cohort(d)
    call([exe,"prepare","--ped",d/"ped.tsv","--snp",d/"snp.tsv","--omics",d/"omics.tsv",
          "--snp-format","2bit","--out",d/"cache"],d/"prepare.log")
    summary=[]; comparisons=[]
    for budget in (0,512):
        forecasts = []
        points = []
        for reverse in (0,1):
            out=d/f"fit-{budget}-{reverse}"
            call([exe,"fit","--cache",d/"cache","--pheno",d/"y.tsv","--trait","trait","--folds-file",d/f"folds{reverse}.tsv",
                  "--metric","rmse","--strict-simplex","--search-policy","grid","--retry-policy","rounds","--trace","hutchinson",
                  "--probe-solver","lanczos","--slq-depth",36,"--trace-rank",16,"--probes",4,"--max-probes",32,"--mc-tol",.18,
                  "--retry-probes",budget,"--probe-seed",19,"--memory-mb",256,"--parallel","weights","--threads",2,"--out",out],d/f"fit-{budget}-{reverse}.log")
            t=read(out/"tuning.tsv")[0]
            pred={r["id"]:float(r["u"]) for r in read(out/"predictions.tsv") if r["role"]=="candidate"}
            assert pred.keys()==set(ids[128:])
            vals=np.array([pred[i] for i in ids[128:]])
            forecasts.append(vals)
            points.append({(v["alpha"],v["beta"]):float(v["mean"]) for v in read(out/"search.tsv") if v["valid"]=="1"})
            summary.append([budget,reverse,t["candidates_visited"],t["candidates_scored"],t["selected_alpha"],t["selected_beta"],
                            t["retry_reserved"],t["retry_used"],t["fold_attempts"],np.corrcoef(vals,u[128:])[0,1]])
        left,right=forecasts
        common=points[0].keys() & points[1].keys()
        overlaps=[]
        for fraction in (.01,.05,.1):
            k=int(np.ceil(len(left)*fraction))
            high=lambda values:set(np.argsort(-values,kind="stable")[:k])
            overlaps.append(len(high(left)&high(right))/k)
        comparisons.append([budget,len(left),len(common),max(abs(points[0][k]-points[1][k]) for k in common),
                           np.max(np.abs(left-right)),*overlaps])
    table(d/"fold_numbering.tsv",["extra_budget","labels_swapped","weights_visited","weights_scored","alpha","beta","reserved",
                                   "actual_probes","fold_attempts","total_latent_cor"],summary)
    table(d/"fold_numbering_ranks.tsv",["extra_budget","unphenotyped","common_scored","max_common_score_delta",
                                         "max_abs_u_delta","top1_overlap","top5_overlap","top10_overlap"],comparisons)
    for f in ("fold_numbering.tsv","fold_numbering_ranks.tsv"):
        print((d/f).read_text(),end="")

if __name__=="__main__":
    main()
