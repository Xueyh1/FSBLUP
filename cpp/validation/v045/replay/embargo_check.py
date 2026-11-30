import argparse,csv,os,subprocess
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser();p.add_argument("exe",type=Path);p.add_argument("cohort",type=Path);p.add_argument("output",type=Path);a=p.parse_args()
d=a.cohort.resolve(); o=a.output.resolve();o.mkdir()
def read(p):
 with p.open() as f:return list(csv.DictReader(f,delimiter="\t"))
def call(args):
 r=subprocess.run(list(map(str,[a.exe.resolve(),*args])),capture_output=True,env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1"))
 if r.returncode: raise RuntimeError(r.stderr)
for fn in ["P","S","O"]:
 (o/fn).write_bytes(b"".join((d/fn).read_bytes().splitlines(keepends=True)[:481]))
tc=o/"cache";call(["prepare","--ped",o/"P","--snp",o/"S","--omics",o/"O","--snp-format","2bit","--grm-method","vanraden-observed","--out",tc])
truth={r["ID"]:float(r["phenotype"]) for r in read(d/"truth.tsv")};z=[]
for m,choices in [("fusion",[(x,b,l) for x,b in [(.125,.25),(.25,.25),(.25,.5),(.5,.25),(.625,.25)] for l in [.125,1.,8.]]),("G-only",[(0,1,l) for l in np.geomspace(.125,8,15)])]:
 histories=[]
 for j,(aa,b,l) in enumerate(choices):
  dd=o/f"inner-{m}-{j}";call(["fit","--cache",tc,"--cache-backend","operator","--pheno",d/"inner","--trait","y","--varcomp","fixed","--lambda",l,"--alpha",aa,"--beta",b,"--out",dd])
  pair=[]
  for path in [d/f"all-assayed-inner-{m}-{j}",dd]:
   rows=[r for r in read(path/"predictions.tsv") if r["role"]=="candidate"]
   assert len(rows)==120
   pair.append(np.sqrt(np.mean([(truth[r["id"]]-float(r["yhat"]))**2 for r in rows])))
  histories.append(pair)
 h=np.array(histories);i,k=h.argmin(axis=0)
 z.append([m,i,k,*choices[i],*choices[k],h[i,0],h[k,1],np.max(abs(h[:,1]-h[:,0]))])
with (o/"embargo.tsv").open("w") as f:
 w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerow(["model","idx_all","idx_embargo","a_all","b_all","l_all","a_embargo","b_embargo","l_embargo","rmse_all","rmse_embargo","max_grid_rmse_difference"]);w.writerows(z)
