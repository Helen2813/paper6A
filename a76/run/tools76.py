from pathlib import Path
import os,sys,numpy as np,hashlib,json,time,multiprocessing as mp,pandas as pd
from concurrent.futures import ProcessPoolExecutor,as_completed
ROOT=Path(os.environ['ROOT']);W=Path(os.environ['WORK']);D=Path(__file__).resolve().parents[1];P=W/'pred';P.mkdir(exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def checkfiles(p):
 for ln in p.read_text().splitlines():
  h,n=ln.split('  ',1);assert sha(p.parent/n)==h,n
def init_lock(code):
 assert __debug__
 checkfiles(D/'LOCK.sha')
 for j in range(71,76):checkfiles(ROOT/f'a{j}/MANIFEST.sha256')
 r=hashlib.sha256(b''.join(p.read_bytes() for p in [D/'LOCK.sha',D/'run/tools76.py',D/f'run/{code}.py'])).hexdigest()
 p=W/f'{code}.stamp'
 if p.exists():assert p.read_text()==r
 else:p.write_text(r)
def masks(tag,k,ids):
 stream=np.random.default_rng(int.from_bytes(hashlib.sha256((tag+k).encode()).digest(),'big'))
 return np.array([np.sort(stream.choice(ids,int(.8*len(ids)),replace=False)) for _ in range(500)])
def cstats(t,e,S,q):
 i=np.flatnonzero(e&(t<=q))
 d,ix=np.unique(t,return_inverse=True)
 f=len(t)-np.cumsum(np.bincount(ix));c=np.bincount(ix[~e],minlength=len(d))
 G=np.r_[1.,np.cumprod(f[:-1]/(f[:-1]+c[:-1]))]
 wt=(G[ix[i]])**-2;later=t[i,None]<t
 den=wt@later.sum(1);out=[]
 for x in S:
  gap=x[i,None]-x
  a=np.subtract(gap>1.e-8,gap< -1.e-8,dtype=np.int8)
  out.append(.5+.5*(wt@(a*later).sum(1))/den if den>0 else np.nan)
 return np.array(out)
def save(p,**kw):
 tmp=p.with_suffix('.tmp')
 with tmp.open('wb') as f:np.savez(f,**kw)
 os.replace(tmp,p)
def queue(name,fn,jobs):
 t=time.monotonic();last=0
 with ProcessPoolExecutor(int(os.getenv('P6_WORKERS',7)),mp_context=mp.get_context('fork')) as pool:
  todo=[pool.submit(fn,*j) for j in jobs]
  for i,r in enumerate(as_completed(todo)):
   r.result()
   if time.monotonic()-last>25 or i+1==len(todo):
    last=time.monotonic();print(name,i+1,'of',len(todo),'elapsed',round(last-t,2),flush=True)
def digestall(tag):
 files=sorted(P.glob(f'{tag}*.npz'))
 with (W/f'{tag}_scores.sha').open('w') as f:
  for v in files:print(sha(v),v.name,sep='  ',file=f)
