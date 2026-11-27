"""Check allele-code orientation on equivalent raw diploid genotypes in B coverage."""
import argparse
import csv
from pathlib import Path
import subprocess
import numpy as np


def write(path, header, rows):
    with path.open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(header);w.writerows(rows)


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def reference(calls, y, train, ns, legacy):
    """Independent B-mode alpha=0 covariance and GLS/BLUP for a fixed ratio."""
    observed=np.where(calls==-9,np.nan,calls.astype(float))
    mean=np.nanmean(observed,axis=0)
    filled=np.where(np.isnan(observed), mean, observed)
    if legacy:
        # R-compatible integer genotype counts use all rows in the denominator.
        n=len(calls)
        p=(2*np.sum(filled==2,axis=0)+np.sum(filled==1,axis=0))/(2*n)
        q=(2*np.sum(filled==0,axis=0)+np.sum(filled==1,axis=0))/(2*n)
    else:
        p=mean/2
        q=1-p
    z=filled-2*p
    h=(z@z.T)/np.sum(2*p*q)
    h[np.arange(ns),np.arange(ns)]+=1e-6
    k=.65*h/np.mean(np.diag(h))+(.35+1e-6)*np.eye(len(y))
    v=k[:train,:train]+np.eye(train)
    vi=np.linalg.solve(v,np.column_stack([y[:train],np.ones(train)]))
    b=vi[:,0].sum()/vi[:,1].sum()
    u=k[train:,:train]@(vi[:,0]-b*vi[:,1])
    return u,u+b,np.max(np.abs(1-p-q))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fsblup',type=Path);parser.add_argument('new_dir',type=Path)
    parser.add_argument('--snps', type=int, default=12)
    parser.add_argument('--alpha', type=float, default=.2)
    parser.add_argument('--pd-policy', choices=['nearPD','strict'], default='nearPD')
    args=parser.parse_args();exe=args.fsblup.resolve();root=args.new_dir.resolve();root.mkdir(parents=True)
    last=32; n=64; m=args.snps
    rng=np.random.default_rng(714)
    ids=[f'i{i:02d}' for i in range(n)]
    g=rng.binomial(2,np.linspace(.08,.35,m),size=(n,m))
    mask_order=[rng.choice(n,size=24,replace=False) for _ in range(m)]
    o=rng.normal(size=(15,4))
    y=rng.normal(size=n)
    write(root/'P',['ID','Sire','Dam'],((i,0,0) for i in ids))
    write(root/'O',['ID',*[f'g{j}' for j in range(o.shape[1])]],([i,*v] for i,v in zip(ids,o)))
    write(root/'Y',['ID','trait'],((i,v if j<last else 'NA') for j,(i,v) in enumerate(zip(ids,y))))
    results=[]
    for missing in (0, 4, 24):
        mask=np.zeros(g.shape,bool)
        for j,random_rows in enumerate(mask_order):
            mask[random_rows[:missing],j]=True
        for alpha in (0.,args.alpha):
            for backend in ('dense','operator'):
                outputs=[]
                legacy_err=0.
                standard=[]
                actions=[]
                freq_gap=0.
                for direction in ('as_is','flipped'):
                    stem=f'{int(missing)}-{direction}'
                    source=root/(stem+'.snp'); cache=root/(stem+'-cache')
                    calls=g.copy() if direction=='as_is' else 2-g
                    if missing:
                        calls[mask]=-9
                    if not cache.exists():
                        write(source,['ID',*[f's{j}' for j in range(m)]],([i,*v] for i,v in zip(ids,calls)))
                        subprocess.run([exe,'prepare','--ped',root/'P','--snp',source,'--snp-format','2bit',
                                        '--omics',root/'O','--out',cache],check=True,capture_output=True)
                    dest=root/(stem+f'-{alpha}-{backend}')
                    result=subprocess.run([exe,'fit','--cache',cache,'--cache-backend',backend,'--pheno',root/'Y',
                        '--trait','trait','--alpha',str(alpha),'--beta','.65','--pd-policy',args.pd_policy,'--varcomp','fixed',
                        '--lambda','1','--out',dest],capture_output=True,text=True)
                    if result.returncode: raise RuntimeError(result.stderr)
                    pred=rows(dest/'predictions.tsv')
                    u=np.array([float(r['u']) for r in pred if r['role']=='candidate'])
                    yh=np.array([float(r['yhat']) for r in pred if r['role']=='candidate'])
                    outputs.append((u,yh))
                    actions.append(rows(dest/'pd.tsv')[-1]['action'])
                    if alpha==0.0:
                        up,yhp,gap=reference(calls,y,last,len(o),True)
                        legacy_err=max(legacy_err,np.max(abs(u-up)),np.max(abs(yh-yhp)))
                        freq_gap=max(gap,freq_gap)
                        standard.append(reference(calls,y,last,len(o),False)[:2])
                (u,v),(w,z)=outputs
                a=np.argsort(-u);b=np.argsort(-w)
                results.append([missing,alpha,backend,np.max(abs(u-w)),np.max(abs(v-z)),
                     np.max(abs(np.argsort(a)-np.argsort(b))),len(set(a[:5])&set(b[:5])),ids[last+a[0]],ids[last+b[0]],
                                legacy_err if standard else '',freq_gap if standard else '',
                                np.max(abs(standard[0][0]-standard[1][0])) if standard else '',
                                np.max(abs(standard[0][1]-standard[1][1])) if standard else '',
                                args.pd_policy,*actions])
    write(root/'orientation.tsv',['missing_per_SNP_of_64','alpha','backend','max_candidate_abs_du','max_candidate_abs_dyhat',
                                 'max_rank_change','top5_overlap','top_original','top_flipped','independent_legacy_max_err','max_abs_1_minus_p_minus_q','standard_max_abs_du','standard_max_abs_dyhat','pd_policy','action_original','action_flipped'],results)
    print((root/'orientation.tsv').read_text())


if __name__=='__main__':
    main()
