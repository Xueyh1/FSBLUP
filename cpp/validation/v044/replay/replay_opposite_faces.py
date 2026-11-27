"""Compare both REML faces and every positive stationary ratio on an SPD 8+2 example.

Run: python replay_opposite_faces.py /absolute/path/to/fsblup NEW_DIRECTORY
Requires NumPy and SciPy. All CLI fits use the same input kernel and phenotype.
"""
import argparse
import csv
import subprocess
from pathlib import Path

import numpy as np
from numpy.polynomial import Polynomial
from scipy.linalg import null_space
from scipy.optimize import brentq


Y = np.array([-.08694089927374374, -.09467376408061068, -.030022680133999335,
              .3455220483273999, .09139320480275459, -.7633452260945675,
              .521406834913869, .01666048153889771])


def save(path, columns, data):
    with path.open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(columns)
        w.writerows(data)


def load(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def fixture(out):
    diagonal = np.geomspace(1e-5, 1, len(Y))
    cov = np.diag(np.r_[diagonal, 1, 1])
    cov[0, 8] = cov[8, 0] = .5 * np.sqrt(diagonal[0])
    cov[7, 9] = cov[9, 7] = .5 * np.sqrt(diagonal[7])
    raw = cov - 1e-6 * np.eye(len(cov))
    np.linalg.cholesky(raw)
    ids = [f"T{i}" for i in range(8)] + ["C1", "C2"]
    save(out/"K.tsv", ["id", *ids], [[name,*row] for name,row in zip(ids,raw)])
    save(out/"y.tsv", ["id","y"], zip(ids,[*Y,"NA","NA"]))
    return cov


def oracle(cov):
    q = null_space(np.ones((1,len(Y))))
    d, rot = np.linalg.eigh(q.T @ cov[:8,:8] @ q)
    energies = (rot.T @ q.T @ Y)**2
    df = len(d)
    # Profile in t=Ve/Vu. If D=prod_i(t+d_i) and A/D=sum_i energy_i/(t+d_i),
    # stationary ratios satisfy df*A'*D - (df-1)*A*D'=0, degree <=2*df-3.
    factors = [Polynomial([z,1.]) for z in d]
    den = np.prod(factors)
    num = sum(w*np.prod(factors[:i]+factors[i+1:]) for i,w in enumerate(energies))
    poly = df*num.deriv()*den - (df-1)*num*den.deriv()
    roots = Polynomial(poly.coef[:2*df-2]).roots()
    ratios = sorted(r.real for r in roots if abs(r.imag)<1e-9*abs(r.real) and r.real>0)

    def score(t):
        h = t + d
        return df * np.sum(energies/h**2)/np.sum(energies/h)-np.sum(1/h)
    cases = [("genetic-zero",0.,energies.mean())]
    for r in ratios:
        t = brentq(score,r*.99,r*1.01,xtol=2e-15)
        g = np.mean(energies/(d+t))
        cases.append(("interior-stationary",g,g*t))
    cases.append(("residual-zero",np.mean(energies/d),0.))
    rows=[]
    for label,g,e in cases:
        variance = g*d+e
        ell = -.5*np.sum(np.log(variance)+energies/variance)
        V = g*cov[:8,:8]+e*np.eye(8)
        sol = np.linalg.solve(V,np.column_stack((Y,np.ones(8))))
        beta = np.sum(sol[:,0])/np.sum(sol[:,1])
        u = g*cov[8:,:8]@(sol[:,0]-beta*sol[:,1])
        rows.append(["independent",label,"",g,e,ell,*u,"",""])
    return rows


def run(exe, out):
    base = [exe,"fit",*[v for a in "AGO" for v in ["--"+a,out/"K.tsv"]],
            "--alpha","0","--beta","0","--pheno",out/"y.tsv","--id","id","--trait","y"]
    rows = []
    for method,trace,near in [("profile-reml","direct",False),("ai-reml","exact",False),
                               ("em-reml","exact",False),("ai-reml","hutchinson",False),
                               ("em-reml","hutchinson",False),("ai-reml","hutchinson",True),
                               ("ai-reml","exact",True)]:
        tag = method+"-"+trace+("-near-face" if near else "")
        dest = out/tag
        args = base+["--varcomp",method,"--out",dest]
        args += ["--solver","direct"] if trace=="direct" else ["--trace",trace]
        if near:
            args += ["--init-vu","1.8","--init-ve","1e-6"]
        p = subprocess.run(args,text=True,capture_output=True)
        (out/(tag+".stderr")).write_text(p.stderr)
        if p.returncode:
            reason = (dest/"failure.txt").read_text().strip() if (dest/"failure.txt").exists() else p.stderr.strip()
            rows.append([tag,reason,p.returncode,"","","","","","",""])
            continue
        model = load(dest/"model.tsv")[0]
        u = {r["id"]:r["u"] for r in load(dest/"predictions.tsv")}
        audit = load(dest/"pcg_summary.tsv")[0]
        rows.append([tag,model["status"],p.returncode,model["Vu"],model["Ve"],model["contrast_loglik"],
                     u["C1"],u["C2"],audit["logdet_se"],audit["updates"]])
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("exe",type=Path)
    p.add_argument("new_output",type=Path)
    args = p.parse_args()
    out = args.new_output.resolve()
    out.mkdir(parents=True,exist_ok=False)
    rows = oracle(fixture(out))
    rows += run(args.exe.resolve(),out)
    save(out/"summary.tsv", ["method","status","exit","Vu","Ve","contrast_loglik",
                             "u_C1","u_C2","logdet_se","updates"], rows)
    print((out/"summary.tsv").read_text(),end="")


if __name__ == "__main__":
    main()
