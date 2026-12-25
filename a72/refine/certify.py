"""Additional post-run audit of unresolved integer thresholds, no model changes."""
from pathlib import Path
import sys,os
import numpy as np,pandas as pd
P=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(P/'budget'))
from run import tasks
def elements(rec,ref):
 _,_,_,_,t,e,a,b,h,*_=rec
 F=np.flatnonzero(e&(t<=h));U=np.flatnonzero(~e&(t<h));L=np.flatnonzero(t>h)
 L=np.flatnonzero(~(e&(t<=h))&~(~e&(t<h)))
 def matrix(x):
  z=x[:,None]-x
  return (z>1e-8).astype(int)-(z< -1e-8)
 w=-ref*(matrix(a)-matrix(b));m=len(U)
 hidden=w[U][:,U]
 base=int(w[np.ix_(F,F)][t[F,None]<t[F]].sum()+w[np.ix_(F,U)].sum()+w[np.ix_(F,L)].sum())
 v=w[np.ix_(U,F)]
 days=np.arange(h+1)
 gains=(hidden.sum(1)+w[np.ix_(U,L)].sum(1))[:,None]+v@((t[F,None]>days).astype(int)*2+(t[F,None]==days))
 gains[t[U,None]>=days]=-10**8
 return base,gains,hidden
def search(base,gains,w,k,target=0,limit=200000):
 m=len(w);maxv=gains.max(1);z=np.abs(w)
 order=np.argsort(-maxv,kind='stable')
 z=z[order][:,order]
 visits=0;high=-10**10;leaves=[]
 def walk(i,r,g,c,sel):
  nonlocal visits,high
  visits+=1
  if visits>limit:raise OverflowError
  if r==0:
   high=max(high,int(c))
   if c>=target:leaves.append(order[sel])
   return
  if len(g)<r:return
  # Upper envelope per remaining vertex, sum the r highest budgets.
  hi=c+np.partition(g,-r)[-r:].sum()+r*(r-1)
  if hi<target:
   high=max(high,int(hi));return
  if r>1:
   s=np.partition(z[i:,i:],-(r-1),axis=1)[:,-(r-1):].sum(1)
   hi=c+np.partition(2*g+s,-r)[-r:].sum()//2
   if hi<target:
    high=max(high,int(hi));return
  walk(i+1,r-1,g[1:]+z[i,i+1:],c+g[0],sel+[i])
  if len(g)>r:walk(i+1,r,g[1:],c,sel)
 walk(0,k,maxv[order],base,[])
 return visits,high,leaves
def iterprobs():
 data=pd.read_csv(P/'out/signs.csv')
 sub=data[(data.loss_status=='bracket')|(data.flip_status=='bracket')]
 for r in tasks():
  if r[0].startswith('ACTG'):break
  for z in sub[(sub.cohort==r[0])&(sub.pair==r[1])&(sub.day==r[2])&(sub.clock==r[3])].itertuples():
   j=set()
   for name in ['loss','flip']:
    if getattr(z,name+'_status')=='bracket':
     j.update(range(int(getattr(z,name+'_lo')),int(getattr(z,name+'_hi'))))
   for k in sorted(j):
    yield r,z,k
if __name__=='__main__':
 for rec,z,k in iterprobs():
  try:
   v,hi,leaves=search(*elements(rec,z.sign_ref),k)
   print(rec[:4],k,v,hi,len(leaves),flush=True)
  except OverflowError:print(rec[:4],'cap',flush=True)
