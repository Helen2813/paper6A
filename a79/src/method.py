"""Compare forecasts using the observed input only. No truth argument."""
from pathlib import Path
import os,sys,hashlib,numpy as np
R=Path(os.environ['ROOT']); W=Path(os.environ['WORK'])
sys.path[:0]=[str(R/'a75/run'),str(R/'a76/run'),str(R/'a72/common')]
import engine75 as g
from tools76 import cstats
from variant import Problem,complete
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def sign(t):return int(t>1e-12)-int(t< -1e-12)
def certify(b):return 1 if b[0]>1e-12 else -1 if b[1]< -1e-12 else 0
def estimate(y,e,S,q,pairs):
 h=q+1;t=(y+e).astype(float)
 m=int(sum(~e&(t<h)))
 c=dict(zip(S,cstats(y,e,list(S.values()),q)))
 ok=g.supported(t,e,h)
 singles={}
 if ok:
  for j,a in S.items():
   pair=Problem(t,e,a,np.zeros_like(a),h,True)
   b=pair.fast()[0]
   assert pair.known and pair.m==m
   singles[j]=(max(0.,.5+b[0]),min(1.,.5+b[1]))
 for key,(a,b) in pairs.items():
  A=S[a];B=S[b];ip=float(c[a]-c[b]);s=sign(ip)
  info=dict(pair=key,m=m,supported=int(ok),ip=ip,leader=s)
  if not ok:
   assert not np.isfinite(ip)
   yield info
   continue
  assert np.isfinite(ip)
  p=Problem(t,e,A,B,h,True);joint=p.fast()[0]
  assert p.known and p.m==m
  sep=(singles[a][0]-singles[b][1],singles[a][1]-singles[b][0])
  ix=max(joint[0],sep[0]),min(joint[1],sep[1])
  assert ix[0]<=ix[1]+1.e-12
  sc,jc,ic=map(certify,(sep,joint,ix))
  info.update(separate=sc,joint=jc,inter=ic,lower=ix[0],upper=ix[1],sw=sep[1]-sep[0],jw=joint[1]-joint[0])
  if s:
   if ic:lo=hi=np.inf if ic==s else 0;cap=0
   else:
    T,E,a1,b1=g.canonical(t,e,A,B)
    lo,hi,_,cap=g.prefix(T,E,a1,b1,h,s,200000)
    if lo>m:lo=np.inf
    if hi>m:hi=np.inf
   assert lo<=hi
   info.update(lo=lo,hi=hi,cap=cap,warning=0 if m==0 else 1 if hi*10<=m else 0 if lo*10>m else -1)
  yield info
