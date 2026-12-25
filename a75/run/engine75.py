"""A75. Prefix/witness and exclusion, independent feasibility checks. Only fixed forecasts."""
import os,sys,ctypes as T
from pathlib import Path
import numpy as np
ROOT=Path(os.environ['ROOT']);WORK=Path(os.environ['WORK'])
HERE=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'a72/budget'),str(ROOT/'a72/refine'),str(ROOT/'a73/extra')]
from solver import solve
from independent import direct,ipcw
from extra import elements,search,test
from run import tasks
lib=T.CDLL(str(WORK/'prefix75.so'))
I=T.c_int
def typ(d):return np.ctypeslib.ndpointer(dtype=d,flags='C_CONTIGUOUS')
i,f,l=map(typ,('i','d','int64'))
lib.prefix75.argtypes=[I,I,I,i,i,f,f,l,i,l,i,I]
lib.prefix75.restype=I
def first(ar):
 a=np.flatnonzero(ar>0)
 return int(a[0]) if len(a) else len(ar)
def prefix(t,e,a,b,h,ref,cap=200000):
 n=len(t);m=int((~e&(t<h)).sum())
 assert __debug__ and e.dtype==bool and 2<=n<=1500 and m<=400 and 1<=h<=3000 and ref in (-1,1)
 assert np.isfinite(a).all() and np.isfinite(b).all() and (t==np.floor(t)).all() and (t>=0).all() and (t[e]>0).all()
 vals=np.full(m+1,-10**12,np.int64);dates=np.zeros((m+1,m),np.int32)
 info=np.zeros(4,np.int32)
 assert lib.prefix75(n,int(h),-ref,np.minimum(t,h+1).astype('i'),e.astype('i'),a,b,vals,dates,np.zeros_like(vals),info,cap)==m
 lo,hi,vis,capped=map(int,info);assert 0<=lo<=hi<=m+1 and hi==first(vals)
 if hi<=m:
  u=~e&(t<h); y=np.where(e,t,h+1.)
  y[u]=np.where(dates[hi]==0,h+1,dates[hi])
  assert (y[u]>t[u]).all() and int((y[u]<=h).sum())==hi
  assert (y[e]==t[e]).all() and np.all(y[~e&~u]>h)
  delta,d=direct(y,a,b,h)
  assert d>0 and round(-ref*delta*2*d)==vals[hi]>0
 return lo,hi,vis,capped
def canonical(t,e,a,b):
 ix=np.lexsort((b,a,e,t))
 return tuple(x[ix] for x in (t,e,a,b))
def supported(t,e,h):
 # At least one comparison whose earlier event and later position cannot change.
 event=t[e&(t<=h)]
 if not len(event):return False
 s=event.min()
 return bool((t[e]>s).any() or (t[~e]>=s).any())
def archived(t,e,a,b,h,ref,refine=False):
 m=int((~e&(t<h)).sum())
 data,up,wt=solve(t,e,a,b,h,-ref)
 lo=first(up);hi=first(wt)
 if refine and lo<hi:
  rec=('', '',0,'',t,e,a,b,h)
  R=elements(rec,ref)
  for q in range(lo,hi):
   try:
    v,raw,leaves=search(*R,q,limit=200000)
   except OverflowError:break
   if max(test(R,leaves,rec),default=-1)>0:break
   lo+=1
 return lo,hi
