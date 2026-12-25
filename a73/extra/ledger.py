"""Exact numerical audit Oracle, restricted synthetic domain. Independent generator."""
from pathlib import Path
import sys,ctypes as T,itertools as it,json,collections
import numpy as np
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parents[1]/'a72'/'budget'))
from solver import solve
lib=T.CDLL(str(P/'libledger.so'))
ip=np.ctypeslib.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS')
fp=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
lib.ledger.argtypes=[T.c_int,T.c_int,ip,ip,fp,fp,ip]
lib.ledger.restype=T.c_int
def oracle(t,e,a,b,H):
 m=np.count_nonzero((~e)&(t<H));o=np.empty((2,m+1),np.int32)
 assert lib.ledger(len(t),H,t.astype('i'),e.astype('i'),a,b,o)==m
 return o
def compressed(t,e,H,naive=False):
 # Only endpoints where a constraint changes plus up to m empty places in each gap.
 u=(~e)&(t<H);m=int(sum(u));J=sorted({1,H,*map(int,t[e&(t<=H)]),*map(int,t[u]+1)})
 ix={1:1}
 for j,z in zip(J[1:],J):ix[j]=ix[z]+1+min(0 if naive else m,j-1-z)
 tt=np.full_like(t,ix[H]+1)
 for i,h in enumerate(t):
  if e[i] and h<=H:tt[i]=ix[int(h)]
  if u[i]:tt[i]=ix[int(h)+1]-1
 return tt,ix[H]
def direct(t,e,a,b,H):
 u=np.flatnonzero(~e&(t<H));m=len(u)
 choices=[range(int(t[i])+1,H+2) for i in u]
 w=lambda i,j,x:int(float(x[i])-float(x[j])>1e-8)-int(float(x[j])-float(x[i])>1e-8)
 matrix=np.array([[w(i,j,a)-w(i,j,b) for j in range(len(t))] for i in range(len(t))])
 ans=np.full((2,m+1),-1000000);n=0
 for times in it.product(*choices):
  s=t.copy();s[u]=times;s[~e&(t>=H)]=H+1
  pp=(s[:,None]<s)&(s[:,None]<=H);assert pp.any()
  val=int(matrix[pp].sum());k=sum(i<=H for i in times)
  ans[:,k]=np.maximum(ans[:,k],[val,-val]);n+=1
 return ans,n
def first(a,z):
 x=np.flatnonzero(a>=z)
 return int(x[0]) if len(x) else None
def build(j,r):
 m=j%9 if j<800 else 9+j%4
 H=int(r.choice([1,2,3,4,7,13,25,45,91] if j<800 else [4,8,16,23]))
 n=m+int(r.integers(2,11))
 e=np.ones(n,bool);e[2:2+m]=False;e[2+m:]=r.integers(0,2,n-m-2)
 t=r.integers(1,H+1,n).astype(float);t[0]=1;t[1]=H+1
 t[~e]=H;t[2:2+m]=r.integers(0,H,m)
 if j%5==0:t[2:2+m]=0
 if j%5==1:t[2:2+m]=H-1
 if j%5==2:t[2:2+m]=r.choice([0,H//2],m)
 a,b=r.integers(-5,6,(2,n)).astype(float)
 if j%7==0:a*=.7e-8
 if j%7==1:b*=1.e-8
 if j%7==2:b=-a
 if j%7==3:a,b=r.normal(size=(2,n))
 if j%7==4:a[2:2+m]=b[2:2+m]
 if j%7==5:a[:2]=1;b[:2]=1
 if j%7==6:b=a.copy()
 z=r.permutation(n)
 return t[z],e[z],a[z],b[z],H
def record(t,e,a,b,H):
 return dict(y=t.astype(int).tolist(),event=e.astype(int).tolist(),A=a.tolist(),B=b.tolist(),Q=H)
def main():
 s=collections.Counter();r=np.random.default_rng(7302426);ex={}
 for j in range(840):
  t,e,a,b,H=build(j,r);ans=oracle(t,e,a,b,H);m=ans.shape[1]-1
  s['cases']+=1;s['directions']+=2;s['cardinalities']+=ans.size
  if j>=800:s['larger']+=1
  if H<=7 and m<=4:
   v,num=direct(t,e,a,b,H);assert np.array_equal(ans,v)
   s['direct_cases']+=1;s['direct_schedules']+=num
  for naive in (False,True):
   y,h=compressed(t,e,H,naive)
   if h==H:continue
   s['rank_only_changed_grid' if naive else 'safe_changed_grid']+=1
   test=oracle(y,e,a,b,h)
   if not np.array_equal(ans,test):
    assert naive
    s['rank_only_mismatch']+=1
    if 'rank' not in ex or len(ex['rank']['y'])>len(t):ex['rank']=dict(**record(t,e,a,b,H),true=ans.tolist(),simplified=test.tolist(),new_day=y.astype(int).tolist(),new_Q=h)
  for sg,true in zip([1,-1],ans):
   d,hi,lo=solve(t,e,a,b,H,sg)
   assert np.all(lo<=true) and np.all(true<=hi) and np.array_equal(hi[:2],true[:2]) and np.array_equal(lo[:2],true[:2])
   s['bound_loose']+=int(np.sum(hi>true));s['witness_suboptimal']+=int(np.sum(lo<true))
   for col,thr in [('loss',0),('flip',1)]:
    x=first(true,thr);l=first(hi,thr);u=first(lo,thr)
    status=d[col+'_status'];s[col+'_'+status]+=1
    assert (status=='exact' and x==l==u and x is not None) or (status=='impossible' and x==l==u==None) or (status=='open' and u is None and l is not None and (x is None or x>=l)) or (status=='bracket' and l<=x<=u and l<u)
    if status in ('bracket','open'):
     key=col+'_'+status+('_unattainable' if x is None else '_attainable')
     if key not in ex or len(ex[key]['y'])>len(t):
      ex[key]=dict(**record(t,e,a,b,H),sigma=sg,exact_N=true.tolist(),upper=hi.tolist(),attained=lo.tolist(),truth=x)
 res=dict(seed=7302426,counts=dict(s),examples=ex)
 print(s);(P/'ledger.json').write_text(json.dumps(res,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':main()
