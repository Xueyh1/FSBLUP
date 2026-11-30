"""Replay the additive-shift convention in precomputed, incomplete-omics (mode B) inputs."""
import argparse, csv, os, subprocess
from pathlib import Path
import numpy as np
from numpy.linalg import solve
def design(seed):
 r=np.random.default_rng(seed)
 n,m,h=64,48,16
 x=r.binomial(2,.32,(n,m)); x=x-x.mean(0); G=x@x.T/(2*.32*.68*m)+np.eye(n)*.8
 z=r.normal(size=(32,h)); z=z-z.mean(0); O=z@z.T/h+np.eye(32)*.8
 d=G.diagonal().mean()/O.diagonal().mean()
 O=O*d
 A=np.eye(n)
 bv=x@r.normal(size=m)/np.sqrt(m)+.8*r.normal(size=n)
 return A,G,O,bv
def predict(A,G,O,y,k,correct,aa=.40,bb=.60):
 n=len(y); s=np.arange(len(O));u=np.arange(len(O),n); B=G[np.ix_(s,s)]+1e-6*np.eye(len(s));Gd=B.diagonal().mean(); Od=O.diagonal().mean()
 b=(B.mean()-Gd)/(O.mean()-Od);c=Gd-b*Od if correct else Od-b*Gd
 t=aa*(b*O+c)+(1-aa)*B
 L=solve(B,G[np.ix_(s,u)]).T
 H=G.copy(); H[np.ix_(s,s)]=t;H[np.ix_(s,u)]=t@L.T; H[np.ix_(u,s)]=L@t;H[np.ix_(u,u)]+=L@(t-B)@L.T
 raw=bb*H/np.diag(H).mean()+(1-bb)*A
 K=raw+np.eye(n)*1e-6; V=K[:k,:k]+np.eye(k); v1=solve(V,np.ones(k)); beta=v1@y[:k]/sum(v1)
 return K[:, :k]@solve(V,y[:k]-beta),raw,np.min(np.linalg.eigvalsh(raw)),(b*O+c).diagonal().mean()-Gd

def write(path, cols, rows):
 with path.open('w') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(cols); w.writerows(rows)
def main():
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('fsblup',type=Path); ap.add_argument('directory',type=Path)
 args=ap.parse_args(); d=args.directory.resolve();d.mkdir(); A,G,O,y=design(129); ids=[f'i{i:02d}' for i in range(64)]
 for nm,v,names in [('A',A,ids),('G',G,ids),('O1',O,ids[:32]),('O2',2*O,ids[:32])]:
  write(d/nm,['ID',*names],([name,*r] for name,r in zip(names,v)))
 write(d/'y',['ID','y'],((s,v if i<32 else 'NA') for i,(s,v) in enumerate(zip(ids,y))))
 rec=[];ref={}
 for c in (1,2):
  reference={}
  for convention in ('legacy','match_moments'):
   u,kraw,smallest,dm=predict(A,G,O*c,y,32,convention=='match_moments')
   reference[convention]=u
   if c==1:ref[convention]=u
   rec.append([c,convention,'',dm,smallest,ids[32+np.argmax(u[32:])],np.max(np.abs(u[32:]-ref[convention][32:])),''])
  for solver in ('direct','pcg'):
   out=d/(solver+str(c));cmd=[args.fsblup.resolve(),'fit','--pheno',d/'y','--trait','y','--alpha','.4','--beta','.6','--lambda','1','--varcomp','fixed','--solver',solver,'--A',d/'A','--G',d/'G','--O',d/('O'+str(c)),'--pd-policy','strict','--write-k','--out',out]
   proc=subprocess.run(list(map(str,cmd)),env=dict(os.environ,OPENBLAS_NUM_THREADS='1'),text=True,capture_output=True)
   if proc.returncode:raise RuntimeError(proc.stderr)
   with (out/'predictions.tsv').open() as f: vv=list(csv.DictReader(f,delimiter='\t'))
   assert [r['id'] for r in vv]==ids
   u=np.array([float(r['u']) for r in vv]); err=np.max(np.abs(u-reference['legacy']))
   assert err<1.e-8,err
   if c==1:ref[solver]=u
   rec.append([c,'CLI',solver,'','',ids[32+np.argmax(u[32:])],np.max(np.abs(u[32:]-ref[solver][32:])),err])
 write(d/'modeB-rescale.tsv',['O_multiplier','method','solver','cal_diag_mean_minus_Gss_diag_mean','min_raw_eigenvalue','top_candidate','max_candidate_du_vs_O1','max_all_u_deviation_from_legacy_oracle'],rec)
if __name__=='__main__':
 main()
