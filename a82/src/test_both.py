"""Enumerate raw calendars and compare pure Python credits to the compiled solver."""
from cross import *
from itertools import product
from collections import Counter
import json
r=np.random.default_rng(821736)
C=Counter()
def test(t,e,a,b,h):
 n=len(t);u=(~e)&(t<h);m=int(sum(u));C['cases']+=1
 def s(x):return int(x>1.e-8)-int(x< -1.e-8)
 def count(x):
  z=[]
  for i in range(n):
   for j in range(n):
    if x[i]<=h and x[i]<x[j]:z.append(s(a[i]-a[j])-s(b[i]-b[j]))
  return sum(z),len(z)
 raw=[[] for k in range(m+1)]
 for z in product(*[([v] if w else list(range(v+1,h+1))+[max(v+1,h+1)])for v,w in zip(t,e)]):
  c,d=count(z);C['calendars']+=1;C['zero_count']+=int(d==0)
  raw[sum(x<=h and not w for x,w in zip(z,e))].append((c,d))
 for p,ref in product((-2,-1,0,1,2),(-1,1)):
  val,bound,w,info=run(t,e,a,b,h,ref,p,cap=-20000)
  exact=np.array([max(ref*100*v-2*p*d for v,d in ar) for ar in raw])
  assert np.all(exact<=bound) and np.all(exact>=val) and np.array_equal(exact[:2],bound[:2])
  for k in range(m+1):
   v,d=count(w(k));assert val[k]==ref*100*v-2*p*d
  C['checked_bounds_and_schedules']+=m+1;C['loose']+=int(sum(exact<bound));C['missed_max']+=int(sum(exact>val))
  for cutoff in (0,1):
   f=lambda x:x>=cutoff
   assert first(bound,f)<=first(exact,f)<=first(val,f)
   C['inexact_first']+=int(first(bound,f)!=first(val,f))
   C['first_checks']+=1
   if first(bound,f)!=first(val,f):C['open_p%d_cut%d'%(p,cutoff)]+=1
# All grouped event histories with three subjects and two days (incl. withdrawals on day 0).
for h in [2]:
 for code in product(range(-h,h+1),repeat=3):
  t=np.abs(code);e=np.array(code)>0
  for s in (0,1,2):
   a,b=r.choice([0.,1.e-8,2.e-8,.2,1.],size=(2,3))
   if s==0:b=a.copy()
   if s==1:b=-a
   test(t,e,a,b,h)
for i in range(625):
 n=int(r.integers(3,9));h=int(r.integers(1,6));t=r.integers(0,h+2,n);e=(r.random(n)<.45)&(t>0)
 if np.prod([h-v+1 for v,w in zip(t,e) if not w and v<h])>1300:continue
 a,b=r.choice([0.,1.e-8,2.e-8,.2,1.,-1.,-2.],size=(2,n));test(t,e,a,b,h)
print(json.dumps(dict(C),indent=2))
