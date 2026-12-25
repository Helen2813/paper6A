"""Conditional KM benchmark for the Rotterdam OS test set, no patient exports."""
import sys, numpy as np, pandas as pd
d=pd.read_csv(sys.argv[1])
late=(d.death==1)&(d.recur==0)&(d.rtime<d.dtime)
t=d[d.year>=1991]
assert (len(d),len(t),late.sum(),late[t.index].sum())==(2982,723,43,4)
y=t.dtime.to_numpy(); e=t.death.to_numpy()==1
u,c=np.unique(y[e],return_counts=True)
s=np.cumprod(1-c/np.array([(y>=v).sum() for v in u]))
def km(q,side='right'):
 return np.r_[1,s][u.searchsorted(q,side=side)]
print('day,denominator,censored,observed_deaths,expected_hidden')
for q in (365,730,1095,1825):
 for side in ['right','left']:
  a=y[~e & ((y<=q) if side=='left' else (y<q))]
  p=1-km(q)/km(a,side)
  assert np.all((p>=0)&(p<=1))
  if side=='right':assert abs(p.sum()-(len(t)*(1-km(q))-(e&(y<=q)).sum()))<1e-8
  print(q,side,len(a),(e&(y<=q)).sum(),round(p.sum(),6),sep=',')
