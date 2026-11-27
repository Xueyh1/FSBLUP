"""Reproduce the full ancestral RHS-panel allocation in the pure pedigree operator."""
import argparse
import csv
import os
from pathlib import Path
import subprocess
import numpy as np


def table(path, header, records):
    with path.open('w') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(records)


def first(path):
    if not path.exists():
        return {}
    with path.open() as stream:
        return next(csv.DictReader(stream, delimiter='\t'))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('out', type=Path)
    args = parser.parse_args()
    exe, root = args.exe.resolve(), args.out.resolve()
    root.mkdir(parents=True)
    def run(command):
        return subprocess.run([str(x) for x in [exe, *command]], capture_output=True,
                              text=True, env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
    train, generations, p, cap = 256, 117, 192, 32
    n=train*generations
    ids=[f'i{i:05}' for i in range(n)]
    # Final generation lines share dams in groups of eight. The training pedigree
    # kernel is then identifiable regardless of unobserved ancestry depth.
    mothers=[ids[n - 2*train + (i // 8 * 8 + 65) % train] for i in range(train)]
    rng=np.random.default_rng(412)
    names=[f'x{i}' for i in range(1,p)]
    table(root/'Y', ['ID','trait',*names],
          ([i,y,*x] for i,y,x in zip(ids[-train:], rng.normal(size=train),rng.normal(size=(train,p-1)))))
    table(root/'S',['ID','snp'], ((key,i%3) for i,key in enumerate(ids)))
    table(root/'O',['ID','omic'], ((key,i%17) for i,key in enumerate(ids)))
    observed=[]
    fixed_rows=[]
    for ancestry in ['short','lines']:
        table(root/'ped',['ID','Sire','Dam'],((key, ids[i-train] if ancestry=='lines' and i>=train else '0',
                                              mothers[i%train] if i>=n-train else '0')
                                             for i,key in enumerate(ids)))
        cache=root/f'cache-{ancestry}'
        prep=run(['prepare','--ped',root/'ped','--snp',root/'S','--omics',root/'O',
                  '--snp-format','2bit','--out',cache])
        if prep.returncode:
            raise RuntimeError(prep.stderr)
        last_predictions=None
        for budget in [32,128]:
            rank=192
            dest=root/f'fixed-{ancestry}-{budget}'
            fit=run(['fit','--cache',cache,'--cache-backend','operator','--cache-storage','stream',
                     '--pheno',root/'Y','--trait','trait','--alpha',0,'--beta',0,
                     '--varcomp','fixed','--lambda',1,'--preconditioner','nystrom',
                     '--pcg-rank',rank,'--memory-mb',budget,'--log-level','error','--out',dest])
            if fit.returncode:
                raise RuntimeError(fit.stderr)
            with (dest/'predictions.tsv').open() as f:
                prediction=np.array([[float(r['u']),float(r['yhat'])] for r in csv.DictReader(f,delimiter='\t')])
            runtime=first(dest/'runtime.tsv')
            memory=first(dest/'cache_usage.tsv')
            size=n if ancestry=='lines' else train + train//8
            fixed_rows.append([ancestry,train,size,rank,budget,8*size*rank/2**20,
                               runtime['peak_rss_kib'],memory['panel_workspace_bytes'],
                               np.max(abs(last_predictions-prediction)) if last_predictions is not None else ''])
            last_predictions=prediction
        for cols in [2,p]:
            dest=root/f'{ancestry}-{cols}'
            fit=run(['fit','--cache',cache,'--cache-backend','operator','--cache-storage','stream',
                     '--pheno',root/'Y','--trait','trait','--covar',','.join(names[:cols-1]),
                     '--alpha',0,'--beta',0,'--varcomp','ai-reml','--trace','hutchinson',
                     '--probes',2,'--max-probes',2,'--slq-depth',2,'--probe-batch',1,
                     '--mode-policy','local','--pcg-rtol','.01','--mc-tol','10','--slq-tol','1',
                     '--reml-tol','.1','--reml-maxiter',12,
                     '--memory-mb',cap,'--log-level','error','--out',dest])
            size=n if ancestry=='lines' else train + train//8
            row=first(dest/'runtime.tsv')
            status=first(dest/'model.tsv')
            usage=first(dest/'cache_usage.tsv')
            observed.append([ancestry,n,train,cols,size,cap,round(8*cols*size/2**20,5),
                             row.get('peak_rss_kib',''), fit.returncode,status.get('status',''),
                             usage.get('requested_rhs',''),fit.stderr.strip().splitlines()[-1] if fit.stderr.strip() else ''])
    table(root/'observed.tsv',['pedigree','pedigree_N','train','fixed_columns','ancestral_N','budget_MiB',
          'ancestral_temp_MiB','peak_rss_KiB','exit','status','feature_requested_rhs','reason'],observed)
    table(root/'fixed_panel.tsv',['pedigree','training','active_ancestors_including_train','nystrom_rank',
          'budget_MiB','single_ancestral_temp_MiB','peak_rss_KiB','feature_panel_workspace_bytes',
          'max_prediction_delta_vs_32MiB'],fixed_rows)
    print((root/'observed.tsv').read_text())
if __name__=='__main__':
    main()
