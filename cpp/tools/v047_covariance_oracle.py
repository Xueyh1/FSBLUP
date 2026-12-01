"""Measure fixed-ratio prediction sensitivity to a whole-population C projection."""
import argparse
import csv
import json
from pathlib import Path
import subprocess

import numpy as np


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, header, rows):
    with path.open("x") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def covariance(path):
    rows = read(path)
    ids = [next(iter(row.values())) for row in rows]
    assert list(rows[0])[1:] == ids
    return ids, np.array([[float(row[i]) for i in ids] for row in rows])


def estimates(k, refs, idx, y):
    v = k[np.ix_(refs, refs)] + 4*np.eye(len(refs))
    np.linalg.cholesky(v)
    halves = np.linalg.solve(v, np.column_stack((y, np.ones_like(y))))
    b = halves[:, 0].sum() / halves[:, 1].sum()
    u = k[np.ix_(idx, refs)] @ (halves[:, 0] - b*halves[:, 1])
    return u, u+b


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("exe", "source", "out"):
        p.add_argument(arg, type=Path)
    p.add_argument("--require-impact", action="store_true")
    a = p.parse_args()
    d = a.out.resolve()
    d.mkdir()
    source = a.source.resolve()
    ids = [r["ID"] for r in read(source/"connected.tsv")]
    # Interleave phenotyped and future individuals among the measured families.
    targets = ids[:64]
    rng = np.random.default_rng(471)
    values = rng.normal(size=len(targets))
    held = np.arange(0, len(targets), 2)
    train = np.arange(1, len(targets), 2)
    write(d/"Y.tsv", ["ID", "y"], ((s, values[j] if j%2 else "NA")
                                   for j,s in enumerate(targets)))
    summary = []
    checked = []
    for case, alpha, beta in [("unrelated", 2, -1), ("connected", .2, .4)]:
        common = ["fit", "--cache", source / (case+"-cache"), "--pheno", d/"Y.tsv",
                  "--trait", "y", "--alpha", alpha, "--beta", beta,
                  "--varcomp", "fixed", "--lambda", 4, "--pd-policy", "nearPD"]
        for backend, budget in [("dense", 160), ("operator", 16), ("operator", 96)]:
            dest = d/f"{case}-{backend}-{budget}"
            cmd = [a.exe.resolve(), *common, "--cache-backend", backend,
                   "--memory-mb", budget, "--out", dest]
            if backend == "dense":
                cmd.append("--write-k")
            cmd = list(map(str, cmd))
            (d/(dest.name+".cmd.json")).write_text(json.dumps(cmd)+"\n")
            result = subprocess.run(cmd, text=True, capture_output=True)
            (d/(dest.name+".stderr")).write_text(result.stderr)
            checked.append([case, backend, budget, result.returncode, result.stderr.splitlines()[-1]])
            if budget == 16:
                assert result.returncode and "MiB" in result.stderr and not (dest/"predictions.tsv").exists()
                continue
            assert not result.returncode, result.stderr
            if backend == "dense":
                full_ids, raw = covariance(dest/"K_raw.tsv")
                used_ids, used = covariance(dest/"K.tsv")
                assert full_ids == used_ids
                idx = np.array([full_ids.index(i) for i in targets])
                ref = idx[train]
                r_u, r_y = estimates(raw, ref, idx, values[train])
                k_u, k_y = estimates(used, ref, idx, values[train])
                norm = np.linalg.norm(used-raw)
                relative = norm/np.linalg.norm(raw)
                jittered = raw+1e-6*np.eye(len(raw))
                projected = np.linalg.norm(used-jittered)/np.linalg.norm(jittered)
                if case == "unrelated":
                    assert abs(projected-.17016020724483835) < 1e-11
            preds = read(dest/"predictions.tsv")
            assert [p["id"] for p in preds] == targets
            actual_u = np.array([float(p["u"]) for p in preds])
            actual_y = np.array([float(p["yhat"]) for p in preds])
            oracle_err = max(np.max(abs(actual_u-k_u)), np.max(abs(actual_y-k_y)))
            assert oracle_err < 1e-8, (case, backend, oracle_err)
            model = read(dest/"model.tsv")[0]
            if a.require_impact:
                for key, expected in [("k_projection_relative_normF", projected),
                                      ("k_used_minus_raw_relative_normF", relative),
                                      ("k_used_minus_raw_normF", norm)]:
                    assert abs(float(model[key])-expected) < 1e-10, (key, model, expected)
                if projected > .05:
                    assert "nearPD changed" in result.stderr
            write(d/(dest.name+"-ids.tsv"),
                  ["id","role","u_raw_sensitivity","yhat_raw_sensitivity","u_used_gls",
                   "yhat_used_gls","u_cli","yhat_cli"],
                  ((p["id"],p["role"],r_u[j],r_y[j],k_u[j],k_y[j],actual_u[j],actual_y[j])
                   for j,p in enumerate(preds)))
            for pct in (1,5,10):
                count = (len(held)*pct+99)//100
                # Stable phenotype order resolves exact ties.
                sets = [set(held[np.argsort(-v[held], kind="stable")[:count]]) for v in (r_u,k_u)]
                summary.append([case,backend,len(raw),len(train),len(held),4,
                                norm,relative,projected,np.max(abs(k_u-r_u)),
                                np.max(abs(k_y-r_y)),oracle_err,pct,count,len(sets[0]&sets[1])])
    write(d/"sensitivity.tsv", ["pedigree","backend","N","reference","candidate","lambda",
          "used_minus_raw_normF","used_minus_raw_relative_normF","projection_relative_normF",
          "max_du_raw_to_used","max_dyhat_raw_to_used","max_error_cli_to_used_gls",
          "top_percent","top_k","overlap"], summary)
    write(d/"exits.tsv", ["pedigree","backend","memory_mib","exit","diagnostic"], checked)


if __name__ == "__main__":
    main()
