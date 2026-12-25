"""A80 weighted directed numerator certificates. Build with bash build.sh."""
import ctypes
from pathlib import Path
import numpy as np

def _ptr(t):
    return np.ctypeslib.ndpointer(dtype=t,ndim=1,flags="C_CONTIGUOUS")

_lib=ctypes.CDLL(str(Path(__file__).resolve().with_name("libmix80.so")))
_lib.mix_bound80.argtypes=[ctypes.c_int]*3+[_ptr(np.int32)]*2+[_ptr(np.float64)]*3+[_ptr(np.int64)]
_lib.mix_bound80.restype=ctypes.c_int

def upper80(t,e,A,B,C,h,r):
    """Return integer upper bounds on 8 D (C_A − (r C_B + (4-r) C_C)/4).

    Exact count k=0,...,m, not prefix maxima. e=1 means observed event.
    Hidden events must be strictly later than recorded t, through h inclusive.
    A caller testing a regret margin must establish D>0 on all calendars.
    """
    t,e,A,B,C=map(np.asarray,(t,e,A,B,C))
    if not (t.shape==e.shape==A.shape==B.shape==C.shape and t.ndim==1 and 2<=len(t)<=10000 and
            all(v.dtype.kind in "fiu" for v in (t,A,B,C)) and e.dtype.kind in "fiub" and
            all(np.isscalar(v) and np.asarray(v).dtype.kind in "fiu" and np.isfinite(v) and int(v)==v for v in (h,r)) and
            1<=h<=10000 and 0<=r<=4 and np.isfinite(t).all() and
            (t>=0).all() and (t==np.floor(t)).all() and ((e==0)|(e==1)).all() and (t[e==1]>0).all()):
        raise ValueError("invalid A80 grouped observations, h or r")
    h,r=int(h),int(r)
    m=int(np.count_nonzero((e==0)&(t<h)))
    if m>1500:
        raise ValueError("A80 cap m=1500")
    out=np.empty(m+1,dtype=np.int64)
    tt=np.ascontiguousarray(np.minimum(t.astype(np.float64),h+1),np.int32)
    ev=np.ascontiguousarray(e,np.int32)
    a,b,c=(np.ascontiguousarray(v,np.float64) for v in (A,B,C))
    status=_lib.mix_bound80(len(t),h,r,tt,ev,a,b,c,out)
    if status!=m:
        raise ValueError(f"invalid A80 inputs or C++ failure {status}")
    return out
