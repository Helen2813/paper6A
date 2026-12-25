"""A82. Recheck every open TCGA candidate in the A80B table."""
from types import SimpleNamespace
from pathlib import Path
import numpy as np, pandas as pd
from multi import tcga, g, D, checkfiles
from concurrent.futures import ProcessPoolExecutor
import os,sys
here=Path(__file__).resolve().parent
def sign(x):
 return (x>1e-8).astype(np.int32)-(x< -1e-8).astype(np.int32)
def verdict(L,H,b):
 return 'excluded' if b<L else ('possible' if b>=H else 'open')
class Audit:
 def __init__(self,panel,row):
  cohort,q,y,e,S,names,clock=panel;h=q+1
  assert len(y)<=1000 and h<=3000 and len(names)==3
  assert clock==row.clock=='same' and cohort==row.cohort and q==row.q and len(y)==row.n
  t=(y+e).astype(float)
  ix=np.lexsort((S[2],S[1],S[0],e,t));self.t=t=t[ix];self.e=e=e[ix];S=np.ascontiguousarray(S[:,ix])
  self.h=h;self.late=np.where(e,t,np.maximum(h+1,t+1))
  E=np.flatnonzero(e&(t<=h));L=np.flatnonzero((e&(t>h))|(~e&(t>=h)));U=self.U=np.flatnonzero(~e&(t<h))
  assert g.supported(t,e,h) and len(U)==row.m and len(E)==row.events
  idx=[names.index(row.model)]+[i for i in range(3) if names[i]!=row.model]
  self.names=[names[i] for i in idx];self.s=S[idx]
  D=np.unique(np.r_[t[E],t[E]+1,t[U]+1,h]).astype(np.int32);self.days=D=D[D<=h]
  W=sign(self.s[:,:,None]-self.s[:,None,:])
  X=np.moveaxis(W[0]-W[1:],0,2);R=self.R=X[U][:,U]
  self.G=(X[U][:,L].sum(1)[:,None,:]+R.sum(1)[:,None,:]+np.einsum('ijv,jd->idv',X[U][:,E],np.sign(t[E,None]-D).astype(int)+1)).astype(np.int32)
  self.base=X[(self.late[:,None]<self.late)&(self.late[:,None]<=h)].sum(0)
  self.ok=t[U,None]<D;self.step=np.sign(D[None,:]-D[:,None])
  self.lo=int(row.mixture_k);self.hi=row.witness_k;self.row=row
  self.res=dict(rival1=self.names[1],rival2=self.names[2])
 def check(self,use,V,p,phase):
  z=self.late.copy();k=len(use)
  for i,d in use:z[self.U[i]]=self.days[d]
  assert np.all(z[~self.e]>self.t[~self.e]) and np.array_equal(z[self.e],self.t[self.e]) and int((z[self.U]<=self.h).sum())==k
  dmask=(z[:,None]<=self.h)&(z[:,None]<z)
  def credit(x):
   gap=(x[:,None]-x)[dmask]
   return int(2*(gap>1e-8).sum()+(np.abs(gap)<=1e-8).sum())
  info=dict(p=p,phase=phase)
  for j,r in enumerate(self.s[1:]):
   v,n=g.direct(z,self.s[0],r,self.h)
   assert n==dmask.sum() and n>0
   assert round(2*n*v)==V[j]==credit(self.s[0])-credit(r)>=0
   info['num'+str(j+1)]=int(V[j]);info['pairs']=int(n)
  assert self.lo<=k<self.hi
  self.hi=k;self.res.update(info)
 def shift(self,i,d):
  return self.R[:,i,None,:]*self.step[:,d][None,:,None]
 def scan(self,p,repair=False):
  Y=self.G.copy();V=self.base.copy();use=[];ok=self.ok.copy()
  for k in range(1,int(min(self.hi-1,len(self.U)))+1):
   scores=p*Y[:,:,0]+(100-p)*Y[:,:,1]
   scores[~ok]=-10**8
   i,d=np.unravel_index(scores.argmax(),scores.shape)
   use.append((i,d));ok[i]=False;V+=Y[i,d]
   if V.min()>=0:
    self.check(use,V,p,'greedy');break
   Y+=self.shift(i,d)
   if repair and k>=self.lo and k>=self.hi-1 and self.repair(use,Y,V,p):break
 def repair(self,use,Y,V,p):
  use=use.copy();Y=Y.copy();V=V.copy()
  ok=self.ok.copy()
  for i,d in use:ok[i]=False
  for _ in range(3):
   modified=False
   for pos in range(len(use)):
    i,d=use[pos]
    Y-=self.shift(i,d);r=V-Y[i,d];ok[i]=self.ok[i]
    score=np.minimum(r[0]+Y[:,:,0],r[1]+Y[:,:,1]);score[~ok]=-10**8
    if score.max()>V.min():
     modified=True
     i,d=np.unravel_index(score.argmax(),score.shape)
     use[pos]=i,d;V=r+Y[i,d]
     if V.min()>=0:
      self.check(use,V,p,'repair');return True
    Y+=self.shift(i,d);ok[i]=False
   if not modified:break
  return False
def certify(o,k,p,cap=200):
 # Upper bound for exact k. Failure or cap reached is always inconclusive.
 w=np.array([p,100-p]);a=o.G@w;a[~o.ok]=-10**8
 edge=np.abs(o.R@w)
 val=a.max(1)
 count=0
 def rec(idx,r,base,v):
  nonlocal count
  if base>=0 and not r:return False
  if not r:return True
  if len(v)<r:return True
  scores=2*v
  if r>1:scores=scores+np.sort(edge[np.ix_(idx,idx)],axis=1)[:,1-r:].sum(1)
  if 2*base+np.sort(scores)[-r:].sum()<0:return True
  count+=1
  if count>cap:return False
  i=scores.argmax();j=idx[i];nidx=np.delete(idx,i)
  v1=np.delete(v,i)
  return rec(nidx,r-1,base+v[i],v1+edge[j,nidx]) and rec(nidx,r,base,v1)
 good=rec(np.arange(len(val)),k,int(o.base@w),val)
 return good,count
def run(job):
 panel,row=job;obj=Audit(panel,row)
 for p in sorted(range(101),key=lambda z:(abs(z-50),z)):
  obj.scan(p)
  if obj.hi==obj.lo:break
 greedy=obj.hi
 if obj.hi>obj.lo:
  for p in sorted(range(101),key=lambda z:(abs(z-50),z)):
   obj.scan(p,True)
   if obj.hi==obj.lo:break
 L=obj.lo;proof=[]
 for k in range(L,int(obj.hi)):
  for p in range(101):
   good,n=certify(obj,k,p)
   if good:
    proof.append(str(k)+'@'+str(p)+'/'+str(n))
    L=k+1
    break
  else:break
 assert obj.lo<=L<=obj.hi
 out=dict(greedy_k=greedy,refined_k=obj.hi,lower=L,proof=' '.join(proof),**obj.res)
 print(row.cohort,row.q,row.model,row.mixture_k,row.witness_k,greedy,obj.hi,out.get('p'),flush=True)
 return out
if __name__=='__main__':
 checkfiles(here/'LOCK.sha')
 panels={(p[0],p[1]):p for p in tcga()};x=pd.read_csv(D/'a80/results/models.csv')
 assert len(panels)==36 and len(x)==102 and x[['cohort','q']].drop_duplicates().shape[0]==34
 assert len(x.query('mixture_k < witness_k'))==11
 jobs=[(panels[a.cohort,a.q],SimpleNamespace(**a._asdict())) for a in x.itertuples() if a.mixture_k<a.witness_k]
 with ProcessPoolExecutor(min(4,int(os.getenv('P6_WORKERS',4)))) as pool:
  updates={job[1].Index:val for job,val in zip(jobs,pool.map(run,jobs))}
 out=[]
 for row in x.itertuples():
  L=row.mixture_k
  item=updates.get(row.Index,dict(greedy_k=row.witness_k,refined_k=row.witness_k,phase='unchanged',lower=L))
  item.setdefault('phase','open')
  item.update(cohort=row.cohort,q=row.q,model=row.model,m=row.m,mixture_k=L,witness_k=row.witness_k)
  for b,name in [(row.m//10,'10pct'),(row.m,'full')]:
   item['old_'+name]=verdict(L,row.witness_k,b)
   item['after_'+name]=verdict(item['lower'],item['refined_k'],b)
  assert item['old_10pct']==x.loc[row.Index,'10pct'] and item['old_full']==x.loc[row.Index,'full']
  out.append(item)
 out=pd.DataFrame(out)
 print(pd.crosstab(out.old_10pct,out.after_10pct));print(pd.crosstab(out.old_full,out.after_full))
 assert (out.lower<=out.refined_k).all()
 print(out.loc[out.mixture_k<out.witness_k,['cohort','q','model','mixture_k','witness_k','lower','refined_k','proof']].to_string(index=False))
 out.to_csv(sys.argv[1],index=False)
