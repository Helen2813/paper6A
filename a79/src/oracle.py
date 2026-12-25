"""Independent A81 1825-day certificate from test scores and public follow-up.

Run python3 -B oracle.py DIRECTORY containing scores81.npz and rotterdam.csv.
No project solver calls. M is twice the total concordance credit of B minus A.
All withheld persons are late at baseline. If i becomes early, its unary
gain against a known event f is w_if times (1+sgn(t_f−day_i)), since it
used to follow f. Every late person contributes w_ij. Within selected
pairs those two late-person charges cancel by antisymmetry; remaining
credit for each selected pair is at most |w_ij|. Charge that entire bound
to the negative endpoint, or half to each endpoint. Summing the largest
positive adjusted unary maxima bounds M for every budget at or below k.
"""
import csv, json, sys
from pathlib import Path
import numpy as np
assert __debug__
q=1825
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('private79')
x=np.load(root/'scores81.npz')
with (root/'rotterdam.csv').open() as f:
 raw=list(csv.DictReader(f))
assert len(raw)==len(x['tr'])==2982 and x['tr'].dtype==bool
data=[r for r,a in zip(raw,x['tr']) if not a]
assert len(data)==723 and np.array_equal([int(r['pid']) for r in data],x['ids'])
assert x['S'].shape==(3,len(data)) and np.isfinite(x['S']).all()
times=np.array([float(r['dtime']) for r in data]);t=np.rint(times).astype(int)
assert np.all(abs(times-t)<=1e-5) and min(t)>=0
assert {r['death'] for r in data}=={'0','1'}
death=np.array([int(r['death']) for r in data],bool)
ff=np.flatnonzero((t<=q)&death)
ll=np.flatnonzero(t>q)
assert len(ff)==164 and len(ll)>0
def order(s):
 z=s[:,None]-s
 return (z>1e-8).astype(int)-(z< -1e-8).astype(int)
def calc(idx,jdx,later):
 a,b=x['S'][idx],x['S'][jdx];w=order(b)-order(a)
 ii=np.flatnonzero((t+later<=q)&~death)
 m=len(ii)
 assert m==114 and np.array_equal(w,-w.T)
 init=np.where((t<=q)&death,t,q+1)
 def evaluate(day):
  assert (day>=np.minimum(q+1,t+later*(~death))).all()
  assert (day[ff]==t[ff]).all()
  delta=day[:,None]<day
  return int(w[delta].sum()),int(delta.sum())
 base,nt=evaluate(init)
 D=np.arange(q+1)
 A=w[np.ix_(ii,ff)]@(1+np.sign(t[ff,None]-D))
 A+=w[np.ix_(ii,np.r_[ll,ii])].sum(1,keepdims=True)
 A[D<t[ii,None]+later]=-10**6
 V=w[np.ix_(ii,ii)];B=A.max(1)
 half_bound=2*B+abs(V).sum(1)
 whole_bound=B+np.maximum(-V,0).sum(1)
 def bound(k):
  def top(row):
   return int(np.sort(np.maximum(row,0))[::-1][:k].sum())
  return base+min(top(whole_bound),top(half_bound)//2)
 assert bound(0)==base
 global_max=bound(m)
 # Every F-L and unequal F-F pair remains comparable in all schedules.
 fixed_d=len(ff)*len(ll)+int((t[ff,None]<t[ff]).sum())
 assert 100*global_max<2*fixed_d
 res=dict(A='DPR'[idx],B='DPR'[jdx],later=later,m=m,M0=base,d0=nt,M_upper_any=global_max,
          fixed_den_min=fixed_d,adverse_margin_above_001=False)
 if jdx==0:
  assert global_max<0
  return res
 assert bound(44)<0
 sel={}
 for step in range(1,46):
  gain=A.copy()
  for j,d in sel.items(): gain+=V[:,j,None]*np.sign(d-D)
  gain[list(sel)]=-10**6
  u,y=np.unravel_index(gain.argmax(),gain.shape)
  sel[u]=y
  for j in list(sel):
   v=A[j].copy()
   for l,d in sel.items():
    if V[j,l]:v+=V[j,l]*np.sign(d-D)
   if v.max()>v[sel[j]]:sel[j]=v.argmax()
  chosen=init.copy()
  for j,d in sel.items():chosen[ii[j]]=d
  assert sum(chosen[ii]<=q)==step
  z,den=evaluate(chosen)
  assert z<=bound(step)
 assert z>0
 res.update(M_upper_upto44=bound(44),M_witness45=z,d_witness45=den,delta_witness45=-z/(2*den),K=45)
 return res
if __name__=='__main__':
 print(json.dumps([calc(i,j,l) for l in (0,1) for i,j in [(1,0),(2,0),(2,1)]],indent=2))
