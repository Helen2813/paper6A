"""Direct enumeration of small integer-day examples with event & score ties."""
from search import *
from itertools import product
import json
rng=np.random.default_rng(224822)
nsamples=300
trials=exclusions=calendars=0
for case in range(nsamples):
 n=int(rng.integers(4,10));q=int(rng.integers(1,6));h=q+1
 e=rng.integers(0,2,n).astype(bool)
 t=rng.integers(0,q+2,n)
 e[:3]=[True,True,False];t[:3]=[0,q+1,1]
 if (~e).sum()>5:e[np.flatnonzero(~e)[5:]]=True
 S=rng.integers(0,6,(3,n)).astype(float)
 if case%3==0:S=S+1e-9*rng.integers(-5,6,(3,n))
 names=['a','b','c'];event_count=(e&(t<=q)).sum();m=(~e&(t<=q)).sum()
 row=SimpleNamespace(cohort='test',q=q,n=n,m=m,model='a',events=event_count,clock='same',mixture_k=0,witness_k=np.inf)
 obj=Audit(('test',q,t,e,S,names,'same'),row)
 ix=np.flatnonzero(~e&(t<=q));ws=np.array([[p,100-p] for p in [0,1,3,17,45,50,53,68,79,99,100]])
 mx=np.full((m+1,len(ws)),-10**8)
 mask=np.where(e,t,q+1)
 for dates in product(*[range(t[i],q+2) for i in ix]):
  z=mask.copy();z[ix]=dates
  k=int(np.sum(z[ix]<=q))
  use=(z[:,None]<z)&(z[:,None]<=q)
  gap=(S[:,:,None]-S[:,None,:])[:,use]
  a=(2*(gap>1e-8)+(np.abs(gap)<=1e-8)).sum(axis=1)
  mx[k]=np.maximum(mx[k],ws@(a[0]-a[1:]))
  calendars+=1
 for k in range(m+1):
  for j,p in enumerate(ws[:,0]):
   proof,steps=certify(obj,k,int(p))
   assert not proof or mx[k,j]<0
   if k<=1:assert proof==(mx[k,j]<0)
   trials+=1;exclusions+=int(proof)
print(json.dumps(dict(instances=nsamples,calendars=calendars,tests=trials,negative_proofs=exclusions,wrong_proofs=0)))
