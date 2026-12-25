from engine75 import *
from ledger import oracle,build,direct as exhaustive
import json,collections
rng=np.random.default_rng(75003875);stats=collections.Counter()
for j in range(1800):
 t,e,a,b,h=build(j%800,rng)
 if j>=800:
  # More difficult near-equivalent scores and tied days.
  a=rng.integers(0,6,len(e)).astype(float)
  b=a+rng.choice([0.,0.,1.,-1.,1e-8,-1e-8],len(e))
 t,e,a,b=canonical(t,e,a,b);assert supported(t,e,h)
 X=oracle(t,e,a,b,h)
 if h<=7 and X.shape[1]<=5:
  z,N=exhaustive(t,e,a,b,h)
  assert np.array_equal(z,X);stats['direct_cases']+=1;stats['direct_schedules']+=N
 stats['cases']+=1
 for ref,truth in zip((-1,1),X):
  true=first(truth)
  lo,hi,vis,cap=prefix(t,e,a,b,h,ref)
  assert lo<=true<=hi
  stats['directions']+=1;stats['branch']+=int(vis>0);stats['bracket']+=int(lo!=hi)
  if vis:
   i,k,_,flag=prefix(t,e,a,b,h,ref,cap=1)
   assert i<=true<=k;stats['cap_test']+=flag
  if j%9==0:
   left,right=archived(t,e,a,b,h,ref)
   assert left<=true<=right;stats['reference_directions']+=1
print(stats)
(WORK/'solver_qc.json').write_text(json.dumps(stats,indent=2,sort_keys=True)+'\n')
