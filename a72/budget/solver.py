from pathlib import Path
import numpy as np,ctypes as ct,sys
P=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(P/'common'))
from budget import upper,ptr
from variant import Problem,complete
from independent import direct
from witness import comp
lib=ct.CDLL(str(Path(__file__).with_name('path.so')))
lib.path.argtypes=[ct.c_int]*3+[ptr(np.int32)]*2+[ptr(np.float64)]*2+[ptr(np.int64),ptr(np.int32),ptr(np.int64)]
lib.path.restype=ct.c_int
def solve(t,e,a,b,h,sig):
 p=Problem(t,e,a,b,h,True);outer=p.fast()[0]
 if not p.known:raise ValueError('No permanent pair')
 assert sig in (-1,1)
 s=upper(t,e,a,b,h,sig)
 u=np.flatnonzero((~e)&(t<h));m=len(u)
 best=np.full(m+1,-10**12,np.int64);z=np.zeros((m+1,m),np.int32);cap=np.empty_like(best)
 n=lib.path(len(t),int(h),sig,np.ascontiguousarray(np.minimum(h+1,t),np.int32),np.ascontiguousarray(e,np.int32),
             np.ascontiguousarray(a,float),np.ascontiguousarray(b,float),best,z.ravel(),cap)
 assert n==m
 bound=np.minimum(s,cap)
 assert best[0]==bound[0]==sig*p.base
 # Preserve every A70 witness. Each template is either k=0 or k=m.
 for tag,y in comp(t,e,a,b,h):
  c,d,_=complete(y,a,b,h)
  k=int((y[u]<=h).sum());assert k in (0,m)
  v=round(sig*c*(2*d))
  if v>best[k]:
   best[k]=v;z[k]=np.where(y[u]<=h,y[u],0)
 assert (best<=bound).all() and (best[:2]==bound[:2]).all()
 if (sig==1 and outer[1]<-1.e-12) or (sig==-1 and outer[0]>1.e-12):
  # An A70 strict certificate excludes both a tie and a reversal at any k.
  bound=np.minimum(bound,-1)
 assert (best<=bound).all()
 def witness(k):
  y=t.copy();y[~e]=np.maximum(t[~e]+1,h+1)
  y[u]=np.where(z[k]==0,h+1,z[k])
  assert np.all(y[~e]>t[~e]) and sum(y[u]<=h)==k and np.array_equal(y[e],t[e])
  return y
 def first(ar,cut):
  j=np.flatnonzero(ar>=cut)
  return int(j[0]) if len(j) else m+1
 def val(k):
  if k>m:return np.nan
  y=witness(k);c,d=direct(y,a,b,h)
  assert round(c*2*d)==sig*best[k]
  return c
 # Check every constructive count with direct C++ pair sums.
 for k in range(m+1):
  c,d,_=complete(witness(k),a,b,h)
  assert round(c*2*d)==sig*best[k]
 data=dict(m=m,baseline=val(0),sign_ref=-sig)
 for name,cut in [('loss',0),('flip',1)]:
  lo,hi=first(bound,cut),first(best,cut)
  status='impossible' if lo>m else 'exact' if lo==hi else 'open' if hi>m else 'bracket'
  data.update({name+'_lo':lo if lo<=m else np.nan,name+'_hi':hi if hi<=m else np.nan,name+'_status':status,name+'_witness':val(hi),name+'_lo_frac':lo/m if lo<=m and m else np.nan,name+'_hi_frac':hi/m if hi<=m and m else np.nan})
 return data,bound,best
