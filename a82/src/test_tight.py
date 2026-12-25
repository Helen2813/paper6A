from tight import *
from itertools import product
import json
rng=np.random.default_rng(822141);cases=cal=checks=proved=0
for _ in range(350):
 h=int(rng.integers(1,6));n=int(rng.integers(3,9))
 t=rng.integers(0,h+2,n);e=rng.random(n)<.4;t[e]=np.maximum(t[e],1);t[:2]=[1,h+1];e[:2]=True
 a,b=rng.choice([0.,1.e-8,-1.e-8,1.,2.,-1.],size=(2,n))
 u=np.flatnonzero(~e&(t<h));m=len(u)
 z=np.array(list(product(*(range(t[i]+1,h+2) for i in u))),dtype=int)
 if len(z)>2500:continue
 y=np.tile(np.where(e,t,h+1),(len(z),1));y[:,u]=z
 kk=(z<=h).sum(axis=1);D=np.zeros(len(z),int);M=D.copy()
 def sign(x):return int(x>1.e-8)-int(x< -1.e-8)
 for i,j in product(range(n),repeat=2):
  mask=(y[:,i]<y[:,j])&(y[:,i]<=h)
  D+=mask;M+=mask*(sign(a[i]-a[j])-sign(b[i]-b[j]))
 cases+=1;cal+=len(z)
 for p,dir in product([-2,-1,0,1,2],[-1,1]):
  val=100*dir*M-2*p*D
  for k in range(m+1):
   mx=val[kk==k].max()
   for mode in range(6):
    cut=1 if p>0 else 0
    upper,_,_=test82(t,e,a,b,h,dir,p,k,mode,cut,10000)
    assert upper>=mx
    checks+=1;proved+=int(upper<cut)
    if mode==1:
     large,_,_=test82(t,e,a,b,h,dir,p,k,mode,10**7,10000)
     assert mx<=large<10**7
print(json.dumps(dict(cases=cases,calendars=cal,tests=checks,exclusions=proved)))
