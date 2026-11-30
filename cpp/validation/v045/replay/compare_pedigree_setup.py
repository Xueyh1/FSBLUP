"""Run HEAD and an optional experimental executable on the exact same generated inputs.
Use replay_pedigree_setup.py first with --width 256 --generations 16 --families 96 --litter 16.
"""
from pathlib import Path
import csv
import argparse
import hashlib
import subprocess
import time
import os
import statistics as st
import numpy as np

def rows(p):
    with p.open() as f: return list(csv.DictReader(f,delimiter='\t'))

def run(c):
    started=time.monotonic()
    r=subprocess.run(list(map(str,c)),capture_output=True,text=True,env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
    if r.returncode: raise RuntimeError(r.stderr)
    return time.monotonic()-started

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def table(p,names,records):
    with p.open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(names); w.writerows(records)

def main():
    cli=argparse.ArgumentParser(description=__doc__)
    for par in ['head_exe','trial_exe','input_dir','out_dir']:
        cli.add_argument(par,type=Path)
    cli.add_argument('--repeats',type=int,default=5)
    a=cli.parse_args()
    root=a.out_dir.resolve();root.mkdir(parents=True)
    inp=a.input_dir.resolve()
    records=[];summary=[]; models={}
    for case in ['founder-control','one-per-pair','full-litters']:
        for i in range(a.repeats):
            exes=[('HEAD',a.head_exe.resolve()),('experimental',a.trial_exe.resolve())]
            for label,exe in exes[::(-1 if i%2 else 1)]:
                out=root/f'{case}-{label}-{i}'
                t=run([exe,'prepare','--ped',inp/f'P-{case}','--snp',inp/'S','--omics',inp/'O','--snp-format','2bit','--out',out])
                topo=digest(out/'topology.tsv')
                records.append([case,label,i,t,topo])
                if i==0 and case=='full-litters': models[label]=(exe,out)
        rr=[r for r in records if r[0]==case]
        assert len({r[4] for r in rr})==1
        times=[st.median([r[3] for r in rr if r[1]==k]) for k in ['HEAD','experimental']]
        summary.append([case,*times,times[0]/times[1],rr[0][4]])
    table(root/'times.tsv',['case','program','run','wall_s','topology_sha256'],records)
    table(root/'summary.tsv',['case','head_median_s','prototype_median_s','speedup','common_topology_sha256'],summary)
    final=rows(inp/'P-full-litters')[-1536:]
    rng=np.random.default_rng(7430)
    table(root/'pheno',['ID','trait'],([r['ID'],rng.normal() if i%2==0 else 'NA'] for i,r in enumerate(final)))
    outfiles=[]
    for label,(exe,cache) in models.items():
        out=root/f'fit-{label}'
        run([exe,'fit','--cache',cache,'--cache-backend','operator','--pheno',root/'pheno','--trait','trait','--alpha','0','--beta','0','--varcomp','fixed','--lambda','1','--threads','1','--out',out])
        outfiles.append(out/'predictions.tsv')
    assert digest(outfiles[0])==digest(outfiles[1])
    table(root/'predictions-check.tsv',['ids','candidates','max_du','max_dyhat','identical_file_sha256'],[[len(final),len(final)//2,0.,0.,digest(outfiles[0])]])
if __name__=='__main__': main()
