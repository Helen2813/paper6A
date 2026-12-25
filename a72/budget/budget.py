"""Cardinality-specific numerator bounds. Run bash build_local.sh first."""
import ctypes
from pathlib import Path
import numpy as np
lib=ctypes.CDLL(str(Path(__file__).with_name('local.so').resolve()))
def ptr(t):return np.ctypeslib.ndpointer(dtype=t,ndim=1,flags='C_CONTIGUOUS')
lib.local_bound.argtypes=[ctypes.c_int]*3+[ptr(np.int32)]*2+[ptr(np.float64)]*2+[ptr(np.int64)]
lib.local_bound.restype=ctypes.c_int
def upper(t,e,A,B,Q,sigma):
    t,e,A,B=map(np.asarray,(t,e,A,B))
    if not(t.shape==e.shape==A.shape==B.shape and t.ndim==1 and 2<=len(t)<=10000 and
           1<=Q<=10000 and Q==int(Q) and sigma in (-1,1) and
           np.isfinite(t).all() and np.isfinite(A).all() and np.isfinite(B).all() and
           (t>=0).all() and (t==np.floor(t)).all() and ((e==1)|(e==0)).all() and
           (t[e==1]>0).all()):raise ValueError('invalid grouped-day records')
    Q=int(Q);m=int(np.sum((e==0)&(t<Q)))
    if m>1500:raise ValueError('resource cap for local bound')
    out=np.empty(m+1,dtype=np.int64)
    tt=np.ascontiguousarray(np.minimum(t,Q+1),np.int32)
    uu=np.ascontiguousarray(e,np.int32)
    a=np.ascontiguousarray(A,np.float64);b=np.ascontiguousarray(B,np.float64)
    r=lib.local_bound(len(t),Q,int(sigma),tt,uu,a,b,out)
    if r!=m:raise ValueError('m mismatch')
    return out
