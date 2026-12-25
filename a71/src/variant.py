"""A69 fixed-sample paired concordance. Technical code for synthetic audits."""
from pathlib import Path
import ctypes as ct
import numpy as np
lib=ct.CDLL(str(Path(__file__).with_name("candidate.so").resolve()))
I=ct.c_int; L=ct.c_longlong; D=ct.c_double
def ptr(dtype):return np.ctypeslib.ndpointer(dtype=dtype,flags='C_CONTIGUOUS')
ip,lp,fp=[ptr(d) for d in (np.int32,np.int64,np.float64)]
lib.outer.argtypes=[I]*5+[ip,fp,fp,ip,lp,fp];lib.outer.restype=None
lib.discrete.argtypes=[I]*4+[ip,fp,fp,L,L,lp];lib.discrete.restype=I
lib.solve.argtypes=[I]*2+[ip]*5;lib.solve.restype=None
lib.complete.argtypes=[I,D,fp,fp,fp,lp];lib.complete.restype=None

def ck(v):
 a=np.asarray(v)
 if a.ndim!=1 or a.dtype.kind not in 'iuf' or a.itemsize>8:raise ValueError('real vector')
 if a.dtype.kind in 'iu' and (np.any(a>2**53) or (a.dtype.kind=='i' and np.any(a<-(2**53)))):raise ValueError('large integer')
 a=np.asarray(a,float)
 if not np.isfinite(a).all():raise ValueError('not finite')
 return a
def sign(x):
 with np.errstate(over='ignore'):return (x>1e-8).astype(np.int32)-(x< -1e-8)
def complete(t,A,B,tau):
 i=np.argsort(t);out=np.zeros(3,np.int64)
 lib.complete(len(t),tau,t[i],A[i],B[i],out)
 return out[0]/(2*out[1]) if out[1] else np.nan,int(out[1]),int(out[2])
def merge(x,y):
 z=np.full(len(x)+len(y)-1,-10**12,dtype=np.int64)
 for j,w in enumerate(y):np.maximum(z[j:j+len(x)],x+w,out=z[j:j+len(x)])
 return z

class Problem:
 def __init__(self,t,d,A,B,tau,discrete):
  t=ck(t);A=ck(A);B=ck(B);d=np.asarray(d);tau=ck([tau])[0]
  n=len(t)
  if not (2<=n<=10000 and d.shape==A.shape==B.shape==t.shape and d.dtype.kind in 'bfiu' and ((d==0)|(d==1)).all() and t.min()>=0 and tau>0):raise ValueError('check values or dimensions')
  d=d.astype(bool)
  if discrete:
   if tau>10000 or not tau.is_integer() or np.any(np.floor(t)!=t) or np.any(t[d]==0):raise ValueError('need integer days 1.. or censors 0..')
  elif len(np.unique(t))!=n or (t==tau).any():raise ValueError('time ties or boundary: specify integer-day estimand')
  i=t.argsort();t=t[i];d=d[i]
  f=d&(t<=tau);u=(~d)&(t<tau)
  j=np.r_[np.flatnonzero(f),np.flatnonzero(u),np.flatnonzero(~(f|u))]
  self.n=n;self.e=e=int(sum(f));self.m=m=int(sum(u));self.L=n-e-m
  self.Q=int(tau) if discrete else e+m+1
  self.disc=discrete;self.A=A[i[j]];self.B=B[i[j]]
  self.day=np.zeros(n,np.int32)
  self.day[:e+m]=t[j[:e+m]].astype(np.int32) if discrete else j[:e+m]+1
 def fast(self):
  m,e=self.m,self.e
  self.cid=np.empty(m,np.int32);s=np.zeros(5,np.int64);ans=np.zeros(4)
  lib.outer(self.n,e,m,self.Q,int(self.disc),self.day,self.A,self.B,self.cid,s,ans)
  self.known,self.tf,self.base,self.b,self.ng=map(int,s)
  self.d0=e*(2*self.n-e-1)//2-self.tf
  self.none=not (self.d0 or m)
  self.zero_possible=bool(not self.d0 or (self.L==0 and e>0 and self.day[e-1]==self.day[0] and m>0 and self.day[e+m-1]<self.day[0] and self.disc))
  if self.none:return None,None
  return (-ans[1],ans[0]),(-ans[3],ans[2])
 def eligible(self):
  if self.none:return 'undefined'
  if not self.m:return 'point'
  if self.disc:
   if self.m>11:return 'day_cap'
   if self.Q>30 and self.Q*3**self.m>6000000:return 'day_work_cap'
   return 'day_dp'
  if self.b>23:return 'component_cap'
  sizes=np.bincount(self.cid)
  if (self.e+1)*sum(int(v)*(1<<(int(v)-1)) for v in sizes if v)>60000000:return 'work_cap'
  return 'continuous_dp'
 def exact(self):
  mode=self.eligible()
  self.iterations=0
  if mode=='undefined':return None
  if mode=='point':return (self.base/(2*self.d0),)*2
  if mode.endswith('cap'):raise ValueError(mode)
  if self.disc:
   ret=np.zeros(6,np.int64)
   code=lib.discrete(self.n,self.e,self.m,self.Q,self.day,self.A,self.B,self.base,self.d0,ret)
   if code!=0:raise RuntimeError(('day ratio solver error',code))
   self.iterations=int(ret[2]+ret[5])
   return ret[3]/ret[4],ret[0]/ret[1]
  e=self.e;m=self.m
  pos=neg=np.zeros(1,np.int64)
  from itertools import groupby
  for _,ix in groupby(np.argsort(self.cid,kind='stable'),lambda i:self.cid[i]):
   h=np.asarray(list(ix))+e;size=len(h)
   with np.errstate(over='ignore'):
    w=sign(self.A[h,None]-self.A)-sign(self.B[h,None]-self.B)
   v=w[:,e+m:].sum(1)
   a=np.vstack([2*w[:,:e].T[::-1].cumsum(0)[::-1],np.zeros(size,int)])+v
   r=np.searchsorted(self.day[:e],self.day[h])
   l=np.empty(size+1,np.int32);u=l.copy()
   lib.solve(size,e,*[np.ascontiguousarray(x,np.int32) for x in (r,a,w[:,h])],l,u)
   pos=merge(pos,u);neg=merge(neg,-l)
  z=e+np.arange(m+1);k=(z>0);den=z*(2*self.n-z-1)
  return ((self.base-neg)[k]/den[k]).min(),((self.base+pos)[k]/den[k]).max()

def bounds(t,d,A,B,tau,discrete,method='fast'):
 p=Problem(t,d,A,B,tau,discrete)
 z=p.fast()
 if method=='exact':return p.exact()
 if method=='fast':return z[0]
 if method=='simple':return z[1]
 raise ValueError('method')
