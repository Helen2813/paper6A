from pathlib import Path
import numpy as np,itertools as it,json
src=Path(__file__).with_name('rot.py').read_text()
exec(src[src.index('def upper'):src.index('def examples')])
rng=np.random.default_rng(238373)
count=checks=0;found={}
for trial in range(1400):
 n=int(rng.integers(4,9));q=int(rng.integers(2,6))
 t=rng.integers(1,q+4,n);e=rng.random(n)<.46
 e[:3]=[1,1,0];t[:3]=[1,q+2,1]
 scores=rng.integers(0,4,(2,n));a,b=np.sign(scores[:,:,None]-scores[:,None,:])
 for l in (0,1):
  u=np.where(~e&(t+l<=q))[0]
  X=np.array(list(it.product(*[([min(q+1,v)] if ob else list(range(v+l,q+1))+[q+1]) for v,ob in zip(t,e)])))
  K=(X[:,u]<=q).sum(1)
  count+=len(X)
  mask=X[:,:,None]<X[:,None,:]
  for raw,c in ((5*a,-1),(-5*b,1),(a-b,0)):
   val=(mask*(raw+c)).sum((1,2))
   assert val.max()<=upper(raw,q,l,c)
   checks+=1
   if c==0:
    best=[int(max(val[K==i])) for i in range(len(u)+1)]
    if best[0]<0 and any(x>0 and y<=0 for x,y in zip(best,best[1:])) and not found:
     found=dict(t=t.tolist(),e=e.tolist(),scores=scores.tolist(),q=q,later=l,exact_k_max=best)
print(json.dumps(dict(calendars=count,checks=checks,nonmonotone=found),indent=2))
