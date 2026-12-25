import numpy as np,pandas as pd,last,json
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
table=pd.read_csv('a82/results/all.csv')
def job(v):
 co,pt,q,clock,t,e,a,b,h,ipcw,*_=v
 t,e,a,b=last.g.canonical(t,e,a,b)
 s=-1 if ipcw>0 else 1
 rows=table[(table.cohort==co)&(table.pair==pt)&(table.day==q)&(table.clock==clock)]
 assert len(rows)==6
 stats=Counter();remain=[]
 for r in rows.itertuples():
  cut=int(r.task=='reverse');p=round(r.margin*100)*(1 if cut else -1)
  args=t,e,a,b,h,s,p
  # no previous exclusion or prior endpoint passed
  lb,ub,w,_=last.run(*args,cap=25000)
  m=len(lb)-1;K=int(min(m+1,r.K))
  assert not np.any(lb[:K]>=cut)
  if K<=m:
   if lb[K]<cut:lb,ub,w,_=last.run(*args,cap=-25000)
   z=w(K)
   i,j=np.triu_indices(len(z),1)
   use=(z[i]!=z[j])&(np.minimum(z[i],z[j])<=h)
   earlier=np.where(z[i]<z[j],i,j)[use];later=np.where(z[i]<z[j],j,i)[use]
   def credit(x):
    d=x[earlier]-x[later]
    return np.where(abs(d)<=1e-8,1,np.where(d>0,2,0)).sum()
   d=len(earlier);v=s*(credit(a)-credit(b))
   assert d and 100*v-2*p*d>=cut and abs(v/(2*d)-r.witness_adverse)<1e-10
   stats['finite']+=1
  stats['smaller_counts']+=K
  for k in np.flatnonzero(ub[:K]>=cut):
   stats['require_tightening']+=1
   if any(last.test82(*args,int(k),mode,cut,30000)[0]<cut for mode in range(6)):continue
   remain.append([r.Index,int(k)])
  stats['rows']+=1
 return stats,remain
if __name__=='__main__':
 stats=Counter();remaining=[]
 with ProcessPoolExecutor(5) as pool:
  for st,ls in pool.map(job,[v for v,prior in last.jobs()]):
   stats.update(st);remaining+=ls
 print(json.dumps(dict(stats=stats,remaining=remaining),indent=2))
