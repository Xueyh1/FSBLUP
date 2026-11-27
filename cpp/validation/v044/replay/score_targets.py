"""Reproduce CV target semantics, training-only target NAs and undefined Pearson predictions."""
import argparse
import csv
import os
from pathlib import Path
import subprocess
import numpy as np


def write(path, headers, rows):
    with path.open("w", newline="") as handle:
        w = csv.writer(handle, delimiter="\t", lineterminator="\n")
        w.writerow(headers)
        w.writerows(rows)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def run():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("binary", type=Path)
    p.add_argument("directory", type=Path)
    args = p.parse_args()
    d = args.directory.resolve()
    d.mkdir(parents=True, exist_ok=False)
    n, train, valid, m = 80, np.arange(24), np.arange(24, 40), 64
    ids = [f"animal{i:03d}" for i in range(n)]
    rng = np.random.default_rng(178)
    x, o = rng.normal(size=(2, n, m))
    layers = {"A": np.eye(n), "G": x @ x.T / m, "O": o @ o.T / m}
    for name, matrix in layers.items():
        write(d / f"{name}.tsv", ["ID", *ids], ([i, *row] for i, row in zip(ids, matrix)))
    y = rng.normal(size=n)
    years = np.where(np.arange(n) < 24, 2019, 2021)

    # Estimate fixed effects using only the training individuals and predict the held-out fold.
    # An intercept shift leaves u invariant and shifts yhat by that same constant.
    def cv_point(a, b, source):
        K = (1-a-b)*layers["A"] + b*layers["G"] + a*layers["O"] + np.eye(n)*1e-6
        inv = np.linalg.solve(K[np.ix_(train, train)] + np.eye(len(train)),
                              np.column_stack((source[train], np.ones(len(train)))))
        intercept = inv[:, 0].sum() / inv[:, 1].sum()
        u = K[np.ix_(valid, train)] @ (inv[:, 0] - intercept*inv[:, 1])
        return u, u + intercept

    # Fixed grid guarantees both transformed runs consider exactly the same 15 models.
    grid = [(i/4, j/4) for i in range(5) for j in range(5-i)]
    oracle = []
    for delta in (0, 100):
        source = y + delta
        for a,b in grid:
            u, yhat = cv_point(a,b,source)
            rmse = lambda p: np.sqrt(np.mean((source[valid] - p)**2))
            oracle.append((delta, a, b, rmse(u), rmse(yhat)))
    write(d/"oracle.tsv", ["shift","alpha","beta","u_RMSE","yhat_RMSE"], oracle)

    rows, predicted = [], {}
    for name, shift, metric, score_col, train_z in [
            ("base", 0, "rmse", "trait", None), ("shifted", 100, "rmse", "trait", None),
            ("shifted_adjusted", 100, "rmse", "target", None),
            ("aux_present", 0, "rmse", "target", None), ("aux_missing", 0, "rmse", "target", "NA"),
            ("pearson", 0, "cor", "trait", None)]:
        src = d/f"{name}.tsv"
        output = d/name
        write(src, ["ID","trait","target","year"],
              ((ids[i],y[i]+shift if i<40 else "NA",
                train_z if train_z is not None and i<24 else y[i] if i<40 else "NA", years[i])
               for i in range(n)))
        command = [args.binary.resolve(),"fit","--pheno",src,"--trait","trait","--year","2020",
                   "--score-col",score_col,"--metric",metric,"--varcomp","fixed","--lambda","1",
                   "--solver","direct","--search-policy","grid","--strict-simplex","--out",output]
        for k in layers:
            command.extend([f"--{k}", d/f"{k}.tsv"])
        r = subprocess.run(command, env=dict(os.environ,OPENBLAS_NUM_THREADS="1"),
                           text=True,capture_output=True)
        (d/f"{name}.stderr").write_text(r.stderr)
        if not r.returncode:
            t=read(output/"tuning.tsv")[0]; search=read(output/"search.tsv")
            base=search[0]
            vals=[float(row["u"]) for row in read(output/"predictions.tsv") if row["role"]=="candidate"]
            predicted[name]=np.array(vals)
            fixed = [row for row in oracle if row[0]==shift]
            best = min(fixed,key=lambda row:row[4])
            rows.append((name,r.returncode,t["selected_alpha"],t["selected_beta"],
                         t["selection_score"],best[1],best[2],best[4],
                         t["numerical_failures"],base["candidate_status"],base["reason"]))
        else:
            rows.append((name,r.returncode,"","","","","","","","",r.stderr.strip().splitlines()[-1]))
    write(d/"observed.tsv",["case","exit","selected_alpha","selected_beta","selection_score",
                            "oracle_yhat_alpha","oracle_yhat_beta","oracle_yhat_rmse",
                            "numerical_failures","origin_status","message"],rows)
    for name in ("base","shifted","shifted_adjusted"):
        if name in predicted:
            print(name,"unique EBVs",len(np.unique(predicted[name])))
    print((d/"observed.tsv").read_text(),end="")
    u1,u2=predicted["base"],predicted["shifted"]
    top1,top2=np.argsort(-u1,kind="stable")[:4],np.argsort(-u2,kind="stable")[:4]
    print("candidate_count",len(u1),"max_abs_delta",abs(u1-u2).max(),"top4_intersection",len(set(top1)&set(top2)))

    # Training responses stay at their initial scale. Pearson is invariant
    # under positive scaling of the validation labels.
    magnitude = np.max(np.abs(y[:40]))
    scale_results = []
    for label, factor in [("ordinary", 1.), ("large", 1.5e308)]:
        src, output = d/f"cor-{label}.tsv", d/f"cor-{label}"
        write(src, ["ID","trait","target","year"],
              ((ids[i], y[i] if i<40 else "NA", (y[i]/magnitude)*factor if i<40 else "NA", years[i])
               for i in range(n)))
        command = [args.binary.resolve(),"fit","--pheno",src,"--trait","trait","--year","2020",
                   "--score-col","target","--metric","cor","--varcomp","fixed","--lambda","1",
                   "--solver","direct","--search-policy","grid","--strict-simplex","--out",output]
        for k in layers:
            command.extend([f"--{k}",d/f"{k}.tsv"])
        result = subprocess.run(command,env=dict(os.environ,OPENBLAS_NUM_THREADS="1"),
                                capture_output=True,text=True)
        t=read(output/"tuning.tsv")[0]
        means=[float(row["mean"]) for row in read(output/"search.tsv") if row["valid"]=="1"]
        scale_results.append((label, factor, result.returncode, t["candidates_scored"],
                              t["selected_alpha"],t["selected_beta"],t["selection_score"],
                              len(set(means))))
    write(d/"pearson_units.tsv",["label","factor","exit","scored","alpha","beta","correlation",
                                 "unique_valid_scores"],scale_results)
    print((d/"pearson_units.tsv").read_text(),end="")

if __name__=="__main__":
    run()
