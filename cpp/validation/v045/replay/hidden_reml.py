"""REML regression: a resolved interior maximum below a finite face-comparison grid."""
import argparse
import csv
import os
import subprocess
from pathlib import Path

import numpy as np
from scipy.linalg import null_space
from scipy.optimize import brentq


H = [4.605415232855286e-06, 9.166928411476202e-06, 2.574192158028543e-05, 2.6925727720324963e-05, 8.813151778720454e-05, 0.0003361007225798439, 0.0026789796778419867, 0.027515872211879146, 0.17618557262214715, 0.8216258100892697, 18.052093739775685, 20.0]
Y = [0.18122153403905958, 0.1822666387338999, 0.22063744855337147, 0.14847945302601473, 0.1164033980809612, 0.16782826915039042, 0.1848873595802555, -0.7976273090533752, -0.38844238921738794, -0.014622994204225151, -0.0005595031851007099, -0.0004719055038639825]


def table(p, head, rows):
    with p.open('w', newline='') as f:
        w=csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(head)
        w.writerows(rows)


def read(p):
    return list(csv.DictReader(p.open(),delimiter='\t'))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe',type=Path)
    parser.add_argument('out',type=Path)
    args=parser.parse_args()
    exe,out=args.exe.resolve(),args.out.resolve()
    out.mkdir(parents=True)
    h,y=np.array(H),np.array(Y)
    n=len(h)
    cov=np.diag(np.r_[h,1,1])
    cov[n,2]=cov[2,n]=.3*np.sqrt(h[2])
    cov[n+1,7]=cov[7,n+1]=-.3*np.sqrt(h[7])
    ids=[f'T{i:02d}' for i in range(n)]+['C1','C2']
    raw=cov-1e-6*np.eye(n+2)
    np.linalg.cholesky(raw)
    table(out/'K.tsv',['ID',*ids],([k,*row] for k,row in zip(ids,raw)))
    table(out/'Y.tsv',['ID','Y'],zip(ids,[*y,'NA','NA']))
    q=null_space(np.ones((1,n)))
    d,rot=np.linalg.eigh(q.T@np.diag(h)@q)
    energy=(rot.T@q.T@y)**2
    def derivative(t):
        z=d+t
        return .5*(len(d)*sum(energy/z**2)/sum(energy/z)-sum(1/z))
    def point(t):
        if np.isinf(t): g,e=0,energy.mean()
        else:
            g=(energy/(d+t)).mean()
            e=g*t
        v=g*d+e
        ell=-.5*sum(np.log(v)+energy/v)
        z=g*h+e
        b=sum(y/z)/sum(1/z)
        u=g*cov[n:,:n]@((y-b)/z)
        return [t,g,e,ell,*u]
    ratios=np.r_[0,np.geomspace(1e-13,1e6,16000)]
    grad=[derivative(t) for t in ratios]
    roots=[brentq(derivative,lo,hi,xtol=1e-16) for lo,hi,left,right in zip(ratios,ratios[1:],grad,grad[1:]) if left*right<0]
    oracle=[point(t) for t in [0,*roots,np.inf]]
    best=max(oracle,key=lambda x:x[3])
    finite_grid=[point(h.mean()*2**(1.5*j)) for j in range(-8,9)]
    table(out/'independent.tsv',['Ve_over_Vu','Vu','Ve','loglik','C1','C2'],oracle)
    table(out/'screen.tsv',['Ve_over_Vu','Vu','Ve','loglik','C1','C2'],finite_grid)
    rows=[]
    for estimator,trace in [('profile-reml','direct'),('ai-reml','exact'),('em-reml','exact'),('ai-reml','hutchinson'),('em-reml','hutchinson')]:
        name=estimator+'-'+trace
        dest=out/name
        args=[exe,'fit',*[v for k in 'AGO' for v in ('--'+k,out/'K.tsv')],'--pheno',out/'Y.tsv','--id','ID','--trait','Y','--alpha','0','--beta','0','--pd-policy','strict','--varcomp',estimator,'--out',dest]
        args+=['--solver','direct'] if trace=='direct' else ['--trace',trace]
        p=subprocess.run(args,capture_output=True,text=True,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'))
        (out/(name+'.stderr')).write_text(p.stderr)
        if p.returncode:
            rows.append([name,p.returncode,p.stderr.splitlines()[-1],*['']*8])
            continue
        m=read(dest/'model.tsv')[0]
        vals={r['id']:float(r['u']) for r in read(dest/'predictions.tsv')}
        audit=read(dest/'pcg_summary.tsv')[0]
        rows.append([name,0,m['status'],m['Vu'],m['Ve'],m['contrast_loglik'],best[3]-float(m['contrast_loglik']),vals['C1'],vals['C2'],audit['logdet_se'],audit['updates']])
    table(out/'cli.tsv',['estimator','exit','status','Vu','Ve','loglik','below_best_by','C1','C2','logdet_se','updates'],rows)


if __name__=='__main__':
    main()
