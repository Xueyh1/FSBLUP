"""Same 15-trial budget for deployment-matched fusion with the G-only boundary in its candidate list."""
import argparse,csv,os,subprocess
from pathlib import Path
import numpy as np
def rows(p):
 with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('binary',type=Path);p.add_argument('availability_run',type=Path);p.add_argument('output',type=Path);a=p.parse_args();d=a.availability_run.resolve();out=a.output.resolve();out.mkdir()
 truth={x['ID']:x for x in rows(d/'truth.tsv')}
 weights=[(a,b,l) for a,b in ((.125,.25),(.25,.25),(.25,.5),(.5,.25),(.625,.25)) for l in (.125,1.,8.)]
 records=[]
 for arm,cache in [('all-assayed',600),('historical-assays',480)]:
  for policy in ['original15','includeG15']:
   # Keep four original interior points and their lambdas; substitute pure G for the (.25,.25) point.
   choices=[(i,w,'fusion',i) for i,w in enumerate(weights)]
   if policy=='includeG15':
    choices=[(i,(0,1,w[2]),'G-only',{.125:0,1.:7,8.:14}[w[2]]) if w[:2]==(.25,.25) else (i,w,m,j) for i,w,m,j in choices]
   results=[]
   for i,w,m,j in choices:
    held=[r for r in rows(d/f'{arm}-inner-{m}-{j}'/'predictions.tsv') if r['role']=='candidate']
    assert len(held)==120 and all(truth[r['id']]['gen']=='3' for r in held)
    rmse=np.sqrt(np.mean([(float(r['yhat'])-float(truth[r['id']]['phenotype']))**2 for r in held]))
    results.append((rmse,i,w))
   rmse,i,w=min(results);o=out/f'{arm}-{policy}'
   cmd=[a.binary.resolve(),'fit','--cache',d/f'cache{cache}','--cache-backend','operator','--pheno',d/'final','--trait','y','--varcomp','fixed','--alpha',w[0],'--beta',w[1],'--lambda',w[2],'--out',o]
   subprocess.run(list(map(str,cmd)),check=True,capture_output=True,env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
   held=[r for r in rows(o/'predictions.tsv') if r['role']=='candidate'];assert len(held)==120 and all(truth[r['id']]['gen']=='4' for r in held)
   pred=np.array([float(r['u']) for r in held]);ref=np.array([float(truth[r['id']]['additive_BV']) for r in held]);latent=np.array([float(truth[r['id']]['total_latent']) for r in held]);
   rank=lambda values:set(np.argsort(-values,kind='stable')[:12])
   records.append([arm,policy,len(choices),*w,rmse,np.corrcoef(pred,ref)[0,1],np.corrcoef(pred,latent)[0,1],len(rank(pred)&rank(ref)),12])
 with (out/'nested-menu.tsv').open('w') as f:
  dw=csv.writer(f,delimiter='\t',lineterminator='\n');dw.writerow(['assays','menu','trials','alpha','beta','lambda','validation_yhat_rmse','r_additive','r_total','hits_additive_top10','k10']);dw.writerows(records)
if __name__=='__main__':main()
