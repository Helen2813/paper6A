from pathlib import Path
import sys,os,tarfile,hashlib,itertools
import numpy as np,pandas as pd
P=Path(__file__).resolve().parents[1];sys.path.insert(0,str(P/'common'))
from models import *
from variant import Problem
from independent import direct
from witness import comp
from km_reference import bounds
def read():
 archive=Path(os.getenv('ACTG_ARCHIVE',P.parent/'inputs72'/'speff2trial_1.0.5.tar.gz'))
 assert hashlib.sha256(archive.read_bytes()).hexdigest()=='ecb3579670c360786da55346f783091f6b71bf6a49a920ab1224d254cd55e4a1'
 with tarfile.open(archive) as tar:
  d=pd.read_csv(tar.extractfile('speff2trial/data/ACTG175.txt'),sep=r'\s+')
 assert len(d)==2139 and d.pidnum.nunique()==len(d) and d.cens.isin([0,1]).all() and d.days.notna().all() and (d.days>=0).all()
 return d
def single(t,e,A,Q,disc):
 if not disc:return bounds(t,e,A,Q)
 p=Problem(t,e,A,np.zeros(len(A)),Q,True)
 lo,hi=p.fast()[0]
 return max(0.,lo+.5),min(1.,hi+.5)
def assess(t,e,A,B,Q,disc):
 p=Problem(t,e,A,B,Q,disc);v=p.fast()[0];assert p.known>0
 poss=[]
 for label,Y in comp(t,e,A,B,Q if disc else 0):
  if not disc:raise RuntimeError()
  assert np.array_equal(Y[e],t[e]) and (Y[~e]>t[~e]).all()
  poss.append(direct(Y,A,B,Q)[0])
 return v,min(poss),max(poss)
def continuous(t,e,A,B,Q):
 p=Problem(t,e,A,B,Q,False);v=p.fast()[0];assert p.known
 ix=np.where(~e&(t<Q))[0];y=t.copy();y[~e]=max(t.max(),Q)+np.arange(1,1+sum(~e))
 values=[direct(y,A,B,Q)[0]]
 for gap in (A-B,A.argsort().argsort()-B.argsort().argsort()):
  for s in (1,-1):
   y[ix[np.argsort(gap[ix]*s,kind='stable')]]=np.linspace(t[t<Q].max(),Q,len(ix)+2)[1:-1]
   assert np.all(y[~e]>t[~e]) and len(np.unique(y))==len(y)
   values.append(direct(y,A,B,Q)[0])
 return v,min(values),max(values)
def trial(d,j):
 T=d.days.to_numpy(float);E=d.cens.to_numpy(bool)
 a,b=samp(T,E,1068,rng(j,'outer'))
 y=T[b];e=E[b]
 fit,pars=fitted(features(d.iloc[a]),T[a],E[a],j)
 raw=fit(features(d.iloc[b]))
 perturb=fit(features(d.iloc[b],rng(j,'features')))
 tt=y+rng(j,'times').uniform(0,.01,len(y))
 seal=hashlib.sha256(np.vstack(raw+perturb).tobytes()).hexdigest()
 facts=dict(split=j,n_train=len(a),n_test=len(b),events_before=int(sum(e&(y<730))),cens_before=int(sum(~e&(y<730))),event_730=int(sum(e&(y==730))),cens_730=int(sum(~e&(y==730))),zero_cd8=int((d.cd80==0).sum()),score_hash=seal,hidden=pars[0],L2=pars[1],inner_best=max(pars[2:]))
 scores=[];pairs=[];outs=[]
 # For integer days strict day <730 is equivalent to <=729 before index shift.
 for variant in ('native','native_end','jitter'):
  disc=variant!='jitter'
  if disc:t=y+1-(~e)*(variant=='native');z=raw
  else:
   t=tt;assert all(len(np.unique(v))==len(t) for v in perturb)
   z=[v.argsort().argsort().astype(float) for v in perturb]
  q=730;aux=[]
  for i,h in enumerate(z):
   c0=ipcw(y if disc else t,e,h,h*0,729 if disc else 730)[1]+.5
   lo,hi=single(t,e,h,q,disc);aux.append((lo,hi))
   scores.append(dict(split=j,clock=variant,model=i+1,ipcw=c0,lo=lo,hi=hi))
  regret=np.zeros((3,3))
  for i,k in itertools.combinations(range(3),2):
   (l,h),u,v=assess(t,e,z[i],z[k],q,True) if disc else continuous(t,e,z[i],z[k],q)
   sl,sh=aux[i][0]-aux[k][1],aux[i][1]-aux[k][0]
   L=max(sl,l);H=min(sh,h)
   assert L-1e-12<=u<=v<=H+1e-12
   def sign(low,high):return int(low>1e-12)-int(high< -1e-12)
   status='strict' if sign(l,h) else 'both' if u<0<v else 'tie' if u==0 or v==0 else 'open'
   pairs.append(dict(split=j,clock=variant,A=i+1,B=k+1,sep_l=sl,sep_u=sh,joint_l=l,joint_u=h,inter_l=L,inter_u=H,achieved_l=u,achieved_u=v,sep_sign=sign(sl,sh),joint_sign=sign(l,h),cert=status,narrowing=1-(h-l)/(sh-sl)))
   regret[i]=np.maximum(regret[i],[-u,-L,-sl]);regret[k]=np.maximum(regret[k],[v,H,sh])
  for i,r in enumerate(regret):outs.append(dict(split=j,clock=variant,model=i+1,achieved=r[0],upper=r[1],separate=r[2]))
 return [facts],scores,pairs,outs
if __name__=='__main__':
 for line in (P/'LOCK_ACTG').read_text().splitlines():
  h,f=line.split('  ');assert hashlib.sha256((P/f).read_bytes()).hexdigest()==h
 assert __debug__
 d=read();out=[]
 for j in range(10):
  out.append(trial(d,j));print('finished',j,flush=True)
 for k,ls in zip(('split','scores','pairs','regret'),zip(*out)):
  pd.DataFrame([r for block in ls for r in block]).to_csv(P/'out'/('actg_'+k+'.csv'),index=False)
