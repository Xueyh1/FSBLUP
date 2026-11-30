"""Audit prospective omics availability on the official multi-generation workload."""
import argparse, csv, os, subprocess, sys
from pathlib import Path
import numpy as np
def load(p):
    with p.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))
def save(p, header, rows):
    with p.open("w") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(header); w.writerows(rows)
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("exe",type=Path); ap.add_argument("cpp",type=Path); ap.add_argument("output",type=Path)
    ap.add_argument("--seed",type=int,default=19); ap.add_argument("--setting",choices=["environment","genetic"],default="environment")
    args=ap.parse_args(); exe=args.exe.resolve(); root=args.output.resolve(); root.mkdir()
    sys.path.insert(0,str(args.cpp.resolve()/"tools"))
    from v044_selection import generate
    ids,g,bv,total,y=generate(root,args.seed,args.setting)
    with (root/"O").open() as f: hdr,*olines=f.readlines()
    result=[]; ledger=[]
    def run(d,args):
        r=subprocess.run(list(map(str,[exe,*args,"--out",d])),capture_output=True,text=True,env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1"))
        (d.with_suffix(".log")).write_text(r.stderr);return r
    def sample(v):
        rank=np.argsort(-v,kind="stable")
        return set(rank[:12])
    for length in (360,480,600):
        omic=root/f"O{length}"
        omic.write_text(hdr+"".join(olines[:length]))
        cache=root/f"cache{length}"
        prep=run(cache,["prepare","--ped",root/"P","--snp",root/"S","--omics",omic,"--snp-format","2bit","--grm-method","vanraden-observed"])
        assert prep.returncode==0,prep.stderr
        ph=root/"final"
        if length==480:
            # The production input has 480 phenotyped/omically measured animals, 120 unphenotyped future animals without omics.
            # Paired reference-only training subset has identical assay coverage.
            generic=["fit","--cache",cache,"--cache-backend","operator","--pheno",ph,"--trait","y","--varcomp","fixed","--lambda",1,"--search-policy","grid","--strict-simplex","--score-prediction","yhat","--metric","rmse"]
            dst=root/"auto-all-ref-omics"; t=run(dst,generic+["--folds",3,"--repeats",1]);ledger.append([length,"operator","auto",t.returncode,t.stderr.strip().splitlines()[-1]])
            dst=root/"fixed-all-ref-omics"; t=run(dst,generic[:generic.index("--search-policy")]+["--alpha",.25,"--beta",.5]);ledger.append([length,"operator","fixed",t.returncode,t.stderr.strip().splitlines()[-1]])
    weights=[(a,b,l) for a,b in ((.125,.25),(.25,.25),(.25,.5),(.5,.25),(.625,.25)) for l in (.125,1.,8.)]
    per_id=[]
    for arm, train_cache, final_cache in [("all-assayed",600,600),("historical-assays",360,480)]:
        def fit(tag,profile,cache,w):
            d=root/f"{arm}-{tag}"; a,b,l=w
            proc=run(d,["fit","--cache",root/f"cache{cache}","--cache-backend","operator","--pheno",root/profile,"--trait","y","--varcomp","fixed","--lambda",l,"--alpha",a,"--beta",b])
            if proc.returncode:
                raise RuntimeError(proc.stderr)
            rr=[r for r in load(d/"predictions.tsv") if r["role"]=="candidate"]
            return np.array([float(r["u"]) for r in rr]),np.array([float(r["yhat"]) for r in rr]),[r["id"] for r in rr]
        for model,choices in [("fusion",weights),("G-only",[(0,1,v) for v in np.geomspace(.125,8,15)])]:
            scores=[]
            for i,w in enumerate(choices):
                pred,yhat,which=fit(f"inner-{model}-{i}","inner",train_cache,w)
                assert which==list(np.array(ids)[g==3])
                scores.append(float(np.sqrt(np.mean((yhat-y[g==3])**2))))
            best=np.argmin(scores); w=choices[best]
            pred,yhat,which=fit(f"final-{model}","final",final_cache,w)
            assert which==list(np.array(ids)[g==4])
            sets=sample(pred)
            result.append([arm,model,train_cache,final_cache,*w,scores[best],np.corrcoef(pred,bv[g==4])[0,1],np.corrcoef(yhat,total[g==4])[0,1],np.corrcoef(yhat,y[g==4])[0,1],len(sets&sample(bv[g==4])),12])
            per_id.extend([[arm,model,k,u,p] for k,u,p in zip(which,pred,yhat)])
    save(root/"per-id.tsv",["assay_policy","model","id","u","yhat"],per_id)
    save(root/"availability.tsv",["assay_policy","model","inner_omics","final_omics","alpha","beta","lambda","inner_validation_yhat_rmse","r_additive","r_total","r_phenotype","additive_top10_hits","denom"],result)
    save(root/"cli-coverage.tsv",["omics_rows","backend","weights","exit","message"],ledger)
if __name__=="__main__": main()
