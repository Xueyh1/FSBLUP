"""Repeat the same selection candidates after equal-distribution environmental reassignments.

Usage: python candidate_environment.py FSBLUP FSBLUP_CPP NEW_OUT [--published V044_SELECTION_OUTPUT]
"""
import argparse
import csv
import os
from pathlib import Path
import subprocess
import sys

import numpy as np


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write(path, header, records):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(records)


def environment_from_simulator(data, seed, setting):
    # Reproduce the released generator's random draws in order and verify its outputs.
    rng = np.random.default_rng(seed)
    per_gen, markers, features, n = 120, 96, 8, 600
    generation = np.arange(n) // per_gen
    p = rng.uniform(.12, .46, markers)
    x = np.empty((n, markers), dtype=int)
    x[:per_gen] = rng.binomial(2, p, size=(per_gen, markers))
    for i in range(per_gen, n):
        prev = (generation[i] - 1) * per_gen
        sire = prev + rng.integers(per_gen // 2)
        dam = prev + per_gen // 2 + rng.integers(per_gen // 2)
        x[i] = (rng.random(markers) < x[sire] / 2).astype(int) + (rng.random(markers) < x[dam] / 2)
    w = (x - 2*p) / np.sqrt(2*p*(1-p))
    direct = w @ rng.normal(size=markers) / np.sqrt(markers)
    genetic = w @ rng.normal(size=(markers, features)) / np.sqrt(markers)
    batch = generation*3 + rng.integers(3, size=n)
    environmental = .6*rng.normal(size=(n, features)) + .8*rng.normal(size=(15, features))[batch]
    weights = rng.normal(size=features) / np.sqrt(features)
    g, e = (.8, .25) if setting == "genetic" else (.25, 1.1)
    truth = rows(data / "truth.tsv")
    ids = [r["ID"] for r in truth]
    numeric = np.loadtxt(data/"O", delimiter="\t", skiprows=1, usecols=range(1,features+1))
    np.testing.assert_allclose(g*genetic+e*environmental, numeric, atol=2e-13)
    np.testing.assert_allclose(direct + (g*genetic) @ weights, [float(r["additive_BV"]) for r in truth], atol=2e-13)
    np.testing.assert_allclose((e*environmental) @ weights, [float(r["omics_environment"]) for r in truth], atol=2e-13)
    assert np.array_equal(batch,[int(r["batch"]) for r in truth])
    return ids, generation, batch, g*genetic, e*environmental, np.array([float(r["additive_BV"]) for r in truth])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for opt in ("exe", "cpp", "new_output"):
        p.add_argument(opt, type=Path)
    p.add_argument("--published", type=Path)
    cfg = p.parse_args()
    exe, out = cfg.exe.resolve(), cfg.new_output.resolve()
    out.mkdir()
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    if cfg.published is None:
        published = out/"published"
        subprocess.run([sys.executable,cfg.cpp.resolve()/"tools/v044_selection.py",exe,published],check=True,env=env)
    else:
        published = cfg.published.resolve()
    selections = rows(published/"selection.tsv")
    result, predictions = [], []
    for seed in (19,42,71):
        for setting in ("genetic","environment"):
            data = published/f"{seed}-{setting}"
            ids, generation, batch, heritable, environment, bv = environment_from_simulator(data,seed,setting)
            candidate = np.flatnonzero(generation == 4)
            candidate_ids = [ids[i] for i in candidate]
            for scheme in ["within_batch","across_generation4"]:
                tag = out/f"{seed}-{setting}-{scheme}"
                tag.mkdir()
                donor = np.arange(len(ids))
                rng = np.random.default_rng(seed+44018)
                groups = [candidate] if scheme == "across_generation4" else [candidate[batch[candidate]==g] for g in np.unique(batch[candidate])]
                for ix in groups:
                    donor[ix] = rng.permutation(ix)
                omics = heritable+environment[donor]
                np.testing.assert_array_equal(donor[:480], np.arange(480))
                write(tag/"O", ["ID",*[f"c{j}" for j in range(omics.shape[1])]],
                             ([s,*r] for s,r in zip(ids,omics)))
                subprocess.run([exe,"prepare","--ped",data/"P","--snp",data/"S","--omics",tag/"O",
                               "--snp-format","2bit","--grm-method","vanraden-observed","--out",tag/"cache"],
                               env=env,check=True,capture_output=True)
                for model in ("G-only","fusion"):
                    chosen = next(r for r in selections if int(r["seed"])==seed and r["setting"]==setting and r["model"]==model and r["target"]=="additive_BV")
                    subprocess.run([exe,"fit","--cache",tag/"cache","--cache-backend","operator","--pheno",data/"final",
                                    "--trait","y","--alpha",chosen["alpha"],"--beta",chosen["beta"],"--lambda",chosen["lambda"],
                                    "--varcomp","fixed","--out",tag/model],env=env,check=True,capture_output=True)
                    def get(directory):
                        v = {r["id"]:float(r["u"]) for r in rows(directory/"predictions.tsv") if r["role"]=="candidate"}
                        assert set(v)==set(candidate_ids)
                        return np.array([v[i] for i in candidate_ids])
                    a, b = get(data/f"{model}-final"), get(tag/model)
                    order = lambda x: np.argsort(-x,kind="stable")
                    k = 12
                    overlap = len(set(order(a)[:k]) & set(order(b)[:k]))
                    affirm = lambda x: np.corrcoef(x,bv[candidate])[0,1]
                    result.append([seed,setting,scheme,model,chosen["alpha"],chosen["beta"],chosen["lambda"],len(a),np.max(abs(a-b)),np.sqrt(np.mean((a-b)**2)),overlap,k,affirm(a),affirm(b)])
                    predictions.extend([seed,setting,scheme,model,i,ids[donor[ix]],bv[ix],v,w] for ix,i,v,w in zip(candidate,candidate_ids,a,b))
    write(out/"sensitivity.tsv",["seed","setting","permutation","model","alpha","beta","lambda","n","max_abs_du","rms_du","shared_top","k","r_BV_original","r_BV_reassigned"],result)
    write(out/"per_id.tsv",["seed","setting","permutation","model","id","environment_donor","true_BV","u_original","u_reassigned"],predictions)
    for setting in ("genetic","environment"):
        for scheme in ("within_batch","across_generation4"):
            for model in ("G-only","fusion"):
                sel=[r for r in result if r[1:4]==[setting,scheme,model]]
                print(setting,scheme,model,"overlap",[r[10] for r in sel],"max",[round(r[8],4) for r in sel],"rms",[round(r[9],4) for r in sel])


if __name__ == "__main__":
    main()
