import itertools,numpy as np
from solver import solve,Problem
g=np.random.default_rng(20267200);cases=cnt=num=loose=miss=0
for j in range(1800):
 n=int(g.integers(3,9));q=int(g.integers(1,6))
 e=g.random(n)<.45;t=g.integers(0,q+1,n).astype(float)+e
 a,b=g.integers(-3,4,(2,n)).astype(float)
 if j%3==0:a*=.75e-8
 p=Problem(t,e,a,b,q,True);p.fast()
 if not p.known:continue
 u=np.where((~e)&(t<q))[0];m=len(u)
 def mat(x):
  z=x[:,None]-x
  return (z>1.e-8).astype(int)-(z< -1.e-8)
 D=mat(a)-mat(b);possible=[set() for k in range(m+1)]
 yy=t.copy();yy[~e]=q+1
 for seq in itertools.product(*[range(int(t[i]+1),q+2) for i in u]):
  yy[u]=seq
  z=(yy[:,None]<yy)&(yy[:,None]<=q)
  assert z.any()
  possible[sum(yy[u]<=q)].add(D[z].sum());num+=1
 for sig in [1,-1]:
  d,hi,low=solve(t,e,a,b,q,sig)
  cases+=1
  for k,z in enumerate(possible):
   assert sig*low[k] in z
   v=max(sig*r for r in z)
   assert low[k]<=v<=hi[k] and (k>1 or low[k]==hi[k])
   cnt+=1;loose+=int(v!=hi[k])
  first=lambda x:next((i for i in range(m+1) if x[i]>0),m+1)
  k=first([max(sig*r for r in z) for z in possible])
  assert first(hi)<=k<=first(low);miss+=(first(hi)!=first(low))
print('Technical PASS',cases,'directions',cnt,'count checks',num,'completion checks',loose,'loose numerator bounds',miss,'noncoincident strict flip brackets')
