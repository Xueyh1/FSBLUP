"""Compare AI/EM in exact scalar pedigree kernels on both sides of the small-n threshold."""
import argparse
import csv
import os
import subprocess
from pathlib import Path

import numpy as np


def table(p, head, rows):
    with p.open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(head)
        w.writerows(rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('out', type=Path)
    args=parser.parse_args()
    dest=args.out.resolve()
    dest.mkdir(parents=True)
    rows=[]
    for n in [64,65,128]:
        d=dest/str(n);d.mkdir()
        rng=np.random.default_rng(3940)
        ids=[f'i{i:03}' for i in range(n+2)]
        y=rng.normal(size=n)
        table(d/'ped.tsv',['ID','Sire','Dam'],([name,0,0] for name in ids))
        table(d/'geno.tsv',['ID',*[f's{i}' for i in range(10)]],([name,*v] for name,v in zip(ids,rng.binomial(2,.3,(n+2,10)))))
        table(d/'omics.tsv',['ID','o1','o2'],([name,*v] for name,v in zip(ids,rng.normal(size=(n+2,2)))))
        table(d/'y.tsv',['ID','trait'],zip(ids,[*y,'NA','NA']))
        env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
        pre=[args.exe,'prepare','--ped',d/'ped.tsv','--snp',d/'geno.tsv','--omics',d/'omics.tsv','--out',d/'cache']
        p=subprocess.run(pre,env=env,capture_output=True,text=True)
        if p.returncode: raise RuntimeError(p.stderr)
        for be in ['dense','operator']:
            for est in ['ai-reml','em-reml']:
                for trace in ['exact','hutchinson']:
                    out=d/f'{be}-{est}-{trace}'
                    p=subprocess.run([args.exe,'fit','--cache',d/'cache','--cache-backend',be,'--alpha','0','--beta','0','--pheno',d/'y.tsv','--id','ID','--trait','trait','--varcomp',est,'--trace',trace,'--out',out],capture_output=True,text=True,env=env)
                    if p.returncode:
                        status=p.stderr.splitlines()[-1]
                        rows.append([n,be,est,trace,p.returncode,status,'','','',''])
                    else:
                        model=next(csv.DictReader((out/'model.tsv').open(),delimiter='\t'))
                        pred=list(csv.DictReader((out/'predictions.tsv').open(),delimiter='\t'))
                        rows.append([n,be,est,trace,0,model['status'],model['Vu'],model['Ve'],pred[-2]['u'],pred[-1]['u']])
    table(dest/'size.tsv',['nref','request_backend','varcomp','trace','exit','state','Vu','Ve','u1','u2'],rows)


if __name__=='__main__':
    main()
