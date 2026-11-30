"""Measure raw-pedigree cache construction for repeated full-sib parent pairs.
Run Python script with FSBLUP executable and a new output directory. Inputs synthetic.
"""
import argparse
import csv
from pathlib import Path
import subprocess
import os
import time
import statistics
import numpy as np

def write(p, columns, rows):
    with p.open('w', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(columns)
        w.writerows(rows)
def inspect(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))

def main():
    c=argparse.ArgumentParser(description=__doc__);c.add_argument('exe',type=Path);c.add_argument('out',type=Path)
    c.add_argument('--width',type=int,default=128);c.add_argument('--generations',type=int,default=10)
    c.add_argument('--families',type=int,default=48);c.add_argument('--litter',type=int,default=12)
    c.add_argument('--repeats',type=int,default=3)
    args=c.parse_args(); root=args.out.resolve();root.mkdir(parents=True); exe=args.exe.resolve()
    w,gens,nfamily,litter=args.width,args.generations,args.families,args.litter
    rng=np.random.default_rng(75531)
    ids=[f'p{i:06}' for i in range(w*gens+nfamily*litter)]
    prev=[]
    for g in range(gens):
        for j in range(w):
            if g==0: sire=dam='0'
            else:
                sire=ids[(g-1)*w+rng.integers(w//2)]
                dam=ids[(g-1)*w+w//2+rng.integers(w//2)]
            prev.append((ids[w*g+j],sire,dam))
    pairs=[(ids[w*(gens-1)+i],ids[w*(gens-1)+w//2+i]) for i in range(nfamily)]
    last=ids[gens*w:]
    write(root/'S',['ID','Locus'],([v,j%3] for j,v in enumerate(ids)))
    write(root/'O',['ID','Omic'],([v,j%7] for j,v in enumerate(ids)))
    metrics=[]
    for case in ['founder-control','one-per-pair','full-litters']:
        tail=[]
        for j,v in enumerate(last):
            p=j//litter
            linked=case=='full-litters' or (case=='one-per-pair' and j%litter==0)
            tail.append((v,*(pairs[p] if linked else ('0','0'))))
        p=root/f'P-{case}'
        write(p,['ID','Sire','Dam'],prev+tail)
        wall=[]
        for run in range(args.repeats):
            out=root/f'{case}-{run}'
            cmd=[exe,'prepare','--ped',p,'--snp',root/'S','--omics',root/'O','--snp-format','2bit','--out',out]
            t=time.monotonic()
            pp=subprocess.run(cmd,capture_output=True,text=True,env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
            if pp.returncode: raise RuntimeError(pp.stderr)
            wall.append(time.monotonic()-t)
        rows=inspect(out/'topology.tsv'); diag={r['ID']:float(r['Aii']) for r in rows};d={r['ID']:float(r['D']) for r in rows}
        if case=='full-litters':
            assert all(len({diag[i] for i in last[p*litter:(p+1)*litter]})==1 and len({d[i] for i in last[p*litter:(p+1)*litter]})==1 for p in range(nfamily))
        metrics.append([case,len(ids),nfamily,litter,sum(r[1]!='0' for r in tail),statistics.median(wall),min(wall),max(wall)])
    write(root/'setup.tsv',['case','total_animals','parent_pairs','siblings_per_pair','linked_terminal_animals','wall_median_s','wall_min_s','wall_max_s'],metrics)
if __name__=='__main__':main()
