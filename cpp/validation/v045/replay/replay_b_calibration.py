"""Reproduce the B affine-calibration effect of an external omics kernel's scale.
Usage: python replay_b_calibration.py /absolute/fsblup NEW_DIR
Requires Python 3 and NumPy. The fixture uses symmetric positive-definite, precomputed matrices.
"""
import argparse
import csv
import os
from pathlib import Path
import subprocess
import numpy as np

def table(path, names, data):
    with path.open('w', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(names)
        w.writerows(data)

def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))

def kernel_table(path, ids, k):
    table(path, ['id', *ids], ([i, *k[j]] for j, i in enumerate(ids)))

def oracle(g, o, s, y, a, b, convention):
    n, ns = len(g), len(s)
    base = g[np.ix_(s, s)] + 1e-6*np.eye(ns)
    dg, do = base.diagonal().mean(), o.diagonal().mean()
    slope = (base.mean() - dg)/(o.mean() - do)
    intercept = do - slope*dg if convention == 'legacy' else dg - slope*do
    calibrated = slope*o + intercept
    regression = np.linalg.solve(base, g[:, s].T).T
    regression[s] = np.eye(ns)
    h = g.copy()
    h[s, s] += 1e-6
    h += regression @ (a*(calibrated-base)) @ regression.T
    k = b*h/np.mean(np.diag(h)) + ((1-b)+1e-6)*np.eye(n)
    vi = np.linalg.solve(k[:len(y), :len(y)] + np.eye(len(y)), np.column_stack([y, np.ones(len(y))]))
    intercept_fit = vi[:, 0].sum()/vi[:, 1].sum()
    u = k[len(y):, :len(y)] @ (vi[:, 0]-intercept_fit*vi[:, 1])
    return k, u, calibrated.diagonal().mean()-dg, calibrated.mean()-base.mean()

def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('exe',type=Path)
    cli.add_argument('new_dir',type=Path)
    args=cli.parse_args()
    root, exe = args.new_dir.resolve(), args.exe.resolve()
    root.mkdir(parents=True)
    rng=np.random.default_rng(2)
    n,m,h,ns,ntr=64,20,8,16,32
    ids=[f'i{i:02}' for i in range(n)]
    s=np.sort(rng.choice(n,ns,replace=False))
    x=rng.normal(size=(n,m))
    x-=x.mean(axis=0)
    g=x@x.T/m + .3*np.eye(n)
    z=rng.normal(size=(ns,h))
    z-=z.mean(axis=0)
    o=z@z.T/h + .8*np.eye(ns)
    dbase=np.mean(g.diagonal()[s])+1e-6
    o*=dbase/np.mean(o.diagonal())
    y=rng.normal(size=ntr)
    kernel_table(root/'A',ids,np.eye(n))
    kernel_table(root/'G',ids,g)
    table(root/'Y',['id','trait'],([i,y[j] if j<ntr else 'NA'] for j,i in enumerate(ids)))
    summary=[]; per_id=[]
    for alpha in [0.,.4]:
        for solver in ['direct','pcg']:
            original={}
            for scale in [1.,1.2,2.]:
                tag=str(scale).replace('.','p')
                op=root/f'O-{tag}'
                kernel_table(op,[ids[j] for j in s],o*scale)
                fit=root/f'{alpha}-{solver}-{tag}'
                cmd=[exe,'fit','--A',root/'A','--G',root/'G','--O',op,'--pheno',root/'Y',
                     '--id','id','--trait','trait','--alpha',str(alpha),'--beta','.6','--solver',solver,
                     '--varcomp','fixed','--lambda','1','--pd-policy','strict','--write-k','--strict-simplex','--threads','1','--out',fit]
                proc=subprocess.run(cmd,text=True,capture_output=True,env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
                if proc.returncode: raise RuntimeError(proc.stderr)
                pred=read(fit/'predictions.tsv')
                candidate=[r for r in pred if r['role']=='candidate']
                assert [r['id'] for r in candidate]==ids[ntr:]
                u=np.array([float(r['u']) for r in candidate])
                km,ref,dd,dm=oracle(g,o*scale,s,y,alpha,.6,'legacy')
                kc,alt,ddc,dmc=oracle(g,o*scale,s,y,alpha,.6,'matched')
                with (fit/'K.tsv').open() as f:
                    kfile=np.loadtxt(f,delimiter='\t',skiprows=1,usecols=range(1,n+1))
                estimates={'cli':u,'matched':alt}
                for label,v in estimates.items():
                    if scale==1: original[label]=v
                    first=original[label]
                    a,b=np.argsort(-first),np.argsort(-v)
                    dif=float(np.max(np.abs(v-first)))
                    summary.append([alpha,solver,scale,label,float(np.linalg.eigvalsh(km if label=='cli' else kc).min()),
                              dd if label=='cli' else ddc,dm if label=='cli' else dmc,dif,
                              int(np.max(np.abs(np.argsort(a)-np.argsort(b)))),len(set(a[:5])&set(b[:5])),ids[ntr+b[0]],
                              float(np.max(np.abs(u-ref))) if label=='cli' else '',float(np.max(np.abs(km-kfile))) if label=='cli' else ''])
                    for i, val in enumerate(v):
                        per_id.append([alpha,solver,scale,label,ids[ntr+i],val])
    table(root/'summary.tsv',['alpha','solver','O_scale','method','K_min_eigen','calibrated_diag_mean_minus_G','calibrated_all_mean_minus_G','max_abs_du','max_rank_change','top5_retained','top_ID','max_CLI_vs_legacy_numpy_u','max_CLI_vs_legacy_numpy_K'],summary)
    table(root/'per_id.tsv',['alpha','solver','O_scale','method','ID','u'],per_id)
if __name__=='__main__':
    main()
