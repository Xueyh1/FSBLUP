"""Rebuild the founder-panel masked B validation from raw G/O features and GLS."""
import argparse
import csv
import json
from pathlib import Path
import subprocess

import numpy as np


def load(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def save(path,header,values):
    with path.open("x") as f:
        w=csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(values)


def run(exe, args, out):
    cmd=list(map(str,[exe,*args,"--out",out]))
    out.with_suffix(".cmd.json").write_text(json.dumps(cmd)+"\n")
    process=subprocess.run(cmd,text=True,capture_output=True)
    out.with_suffix(".stderr").write_text(process.stderr)
    assert process.returncode==0, process.stderr


def oracle(g, o, measured, y, a, b):
    """No FSBLUP matrices, selected weights or estimated coefficients enter this calculation."""
    base=g[np.ix_(measured,measured)]+1e-6*np.eye(len(measured))
    diag=lambda k: k.diagonal().mean()
    h=g.copy()
    h[measured, measured]+=1e-6
    if a:
        slope=(base.mean()-diag(base))/(o.mean()-diag(o))
        calibrated=slope*o+(diag(base)-slope*diag(o))
        loading=np.linalg.solve(base,g[:,measured].T).T
        loading[measured]=np.eye(len(measured))
        h+=a*loading@(calibrated-base)@loading.T
    k=b*h/diag(h)+(1-b+1e-6)*np.eye(len(g))
    v=k[np.ix_(measured,measured)]+np.eye(len(measured))
    coef=np.linalg.solve(v,np.column_stack([np.ones(len(y)),y]))
    intercept=coef[:,1].sum()/coef[:,0].sum()
    u=k[:,measured]@(coef[:,1]-coef[:,0]*intercept)
    return u, u+intercept


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("exe","input","out"):
        p.add_argument(key,type=Path)
    args=p.parse_args()
    src=args.input.resolve()
    d=args.out.resolve()
    d.mkdir()
    families=load(src/"P")
    assert all(r["Sire"]==r["Dam"]=="0" for r in families)
    ids=[r["ID"] for r in families]
    ordered=lambda tab: {r["ID"]:r for r in tab}
    features=ordered(load(src/"S"))
    snp=np.array([[float(v) for k,v in features[i].items() if k!="ID"] for i in ids])
    assert np.isin(snp,[0,1,2]).all()
    freq=snp.mean(axis=0)/2
    centered=snp-2*freq
    g=centered@centered.T/(2*freq@(1-freq))
    raw=load(src/"O-fpkm-1.0-32-cache"/"O.fpkm.tsv")
    expr=ordered(raw)
    trait=ordered(load(src/"ph"))
    ref=[i for i in ids if trait[i]["y"]!="NA"]
    train=[i for i in ref if trait[i]["ngen"]=="0"]
    valid=[i for i in ref if i not in train]
    assert (len(ids),len(train),len(valid))==(64,12,20)
    x=np.array([[float(v) for k,v in expr[i].items() if k!="ID"] for i in train])
    keys=[k for k in raw[0] if k!="ID"]
    keep=((x<.1).mean(axis=0)<.95)&(x.std(axis=0,ddof=1)>0)
    assert keep[keys.index("rare")]
    x=x[:,keep]
    z=(x-x.mean(0))/x.std(0,ddof=1)
    o=z@z.T/z.shape[1]
    combos=[(.4,.6),(0.,1.)]
    save(d/"menu.tsv",["alpha","beta","lambda"],[(a,b,1) for a,b in combos])
    y=np.array([float(trait[i]["y"]) for i in train])
    oracle_values={w:oracle(g,o,[ids.index(i) for i in train],y,*w) for w in combos}
    differences=[]
    for variation in ("original","change-validation-omics","change-validation-y"):
        ph=d/(variation+".ph")
        valtruth={i:float(trait[i]["y"])+(30 if variation.endswith("-y") else 0) for i in valid}
        save(ph,["ID","y","ngen"],((i,valtruth.get(i,trait[i]["y"]),trait[i]["ngen"]) for i in ids))
        cache=src/"O-fpkm-1.0-32-cache"
        if variation.endswith("-omics"):
            changed=d/"altered-O"
            save(changed,["ID",*keys],
                 ([i,*[float(r[k])+(1000*(1+keys.index(k)) if i in valid else 0)
                       for k in keys]] for i,r in expr.items()))
            cache=d/"altered-cache"
            run(args.exe,["prepare","--ped",src/"P","--snp",src/"S","--omics",changed,
                          "--omics-type","fpkm"],cache)
        for backend in ("dense","operator"):
            for target in ("u","yhat"):
                out=d/f"{variation}-{backend}-{target}"
                run(args.exe,["fit","--cache",cache,"--cache-backend",backend,"--pheno",ph,
                    "--trait","y","--ngen",0,"--varcomp","fixed","--weight-menu",d/"menu.tsv",
                    "--omics-availability","mask-validation-omics","--b-calibration","match-moments",
                    "--pd-policy","nearPD","--write-cv-predictions","--metric","rmse",
                    "--score-prediction",target],out)
                for row in load(out/"search.tsv"):
                    a,b=row["alpha"],row["beta"]
                    u,yhat=oracle_values[float(a),float(b)]
                    expected=dict(zip(ids,u if target=="u" else yhat))
                    rmse=np.sqrt(np.mean([(valtruth[i]-expected[i])**2 for i in valid]))
                    preds=load(out/"cv_predictions"/f"{a}_{b}_1_r1f1.tsv")
                    assert {r["id"] for r in preds}==set(valid)
                    for r in preds:
                        j=ids.index(r["id"])
                        du=float(r["u"])-u[j]
                        dy=float(r["yhat"])-yhat[j]
                        dl=float(row["r1f1"])-rmse
                        assert max(abs(du),abs(dy),abs(dl))<1e-8,(du,dy,dl)
                        differences.append([variation,backend,target,a,b,r["id"],u[j],yhat[j],du,dy,rmse,dl])
    save(d/"per-id.tsv",["variation","backend","target","alpha","beta","id","oracle_u",
         "oracle_yhat","cli_minus_oracle_u","cli_minus_oracle_yhat","oracle_rmse",
         "cli_minus_oracle_rmse"],differences)


if __name__=="__main__":
    main()
