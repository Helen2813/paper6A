import numpy as np
from cert import assess
from models import *
from weights import *
from independent import ipcw,direct
from scipy.optimize import check_grad
rng=np.random.default_rng(87161)
n=90
t=rng.integers(0,1900,n);t[-1]=2200
e=rng.random(n)<.83;e[0]=True;t[0]=0
a=rng.normal(size=(n,9))
b=rng.normal(0,.1,9);g=[riskblock(a,t,e)]
assert check_grad(lambda v:loval(v,g)[0],lambda v:loval(v,g)[1],b)<1e-5
def brute(v):
 h=a@v;return np.mean([logsumexp(h[t>=t[i]])-h[i] for i in np.where(e)[0]])+.05*v@v
assert abs(brute(b)-loval(b,g)[0])<1e-11
assert group('Stage IIIC1')==3 and group('G2',True)==2 and group('stage X')<0
y=np.repeat(['a','b','c'],30);x=rng.normal(size=(n,190));train=np.arange(n)%2==1
model,_=build(x,y,a,t,e,train,'a');sc=controls(model,'toy')
for h in DAYS:
 z=np.arange(40.)
 for clock in ('conservative','end'):
  v=assess(z,np.ones(40,bool),-z,z,h,clock)
  assert v['A70_lo']==v['A70_hi']==1 and v['cert']=='A'
  v=assess(z,np.ones(40,bool),z,z,h,clock)
  assert v['cert']=='tie' and v['A70_width']==0
for n in [25,44,90]:
 tt=t[:n].copy();ee=e[:n].copy()
 tt[1:4]=[0,1,1];ee[1:4]=[0,0,1]
 scores={s:m[:n] for s,m in sc.items()}
 for met,(l,r) in PAIRS.items():
  for clock in ('conservative','end'):
   assess(tt,ee,scores[l],scores[r],365,clock)
 org=np.arange(n)//3
 dd=rows('toy',tt,ee,scores,org,nb=103,ng=55)
 w,_=groups('toy',org,103,55)
 for h in DAYS:
  uv=[]
  for weight in w[1:104]:
   ii=np.repeat(np.arange(n),weight.astype(int))
   uv.append(ipcw(tt[ii],ee[ii],scores['clin'][ii],scores['rna'][ii],h)[:2])
  for v,arm in enumerate(['product','uno']):
   j=dd['clin_vs_RNA',h]
   assert np.allclose([j[arm+'_l'],j[arm+'_u'],j[arm+'_valid']],interval(np.array(uv)[:,v]),equal_nan=True,atol=1e-11,rtol=0)
print('PASS toy Breslow gradient, direct loss, scoring, days 0 and ties, full-data positive and self controls, both IPCW formulas vs expanded resamples.')
