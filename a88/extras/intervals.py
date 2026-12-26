"""A87 post hoc paired patient bootstrap on the locked A81 predictions. Does not fit any model."""
import sys, os, json, hashlib
from pathlib import Path
import numpy as np, pandas as pd
if not __debug__:raise RuntimeError("Use ordinary Python without optimization")
R=Path(os.environ['ROOT']); W=Path(os.environ['WORK'])
base=Path(__file__).resolve().parents[1];dest=base/'results'
sys.path.insert(0,str(R/'a71/src'))
from independent import ipcw
days=[365,730,1095,1825]
pairs={'P-D':(1,0),'R-D':(2,0),'R-P':(2,1)}
def orig():
 assert hashlib.sha256((W/'rotterdam.csv').read_bytes()).hexdigest()==(R/'a79/a81/DATA.sha').read_text().split()[0]
 p=np.load(W/'scores81.npz')
 S=p['S'];assert S.shape==(3,723)
 assert hashlib.sha256(S.tobytes()).hexdigest()==(R/'a79/a81/scores.sha').read_text().split()[0]
 x=pd.read_csv(W/'rotterdam.csv',usecols=['year','pid','death','dtime'])
 assert np.array_equal(x.year<1991,p['tr'])
 x=x[~p['tr']]
 assert np.array_equal(x.pid,p['ids']) and x.pid.is_unique
 assert np.all(np.abs(x.dtime-np.rint(x.dtime))<1e-5)
 return S,x.dtime.round().to_numpy(int),x.death.to_numpy(bool)
def run():
 B=1999
 seed='P6_A87_R01|rotterdam|paired|1999'
 rng=np.random.Generator(np.random.PCG64(int.from_bytes(hashlib.sha256(seed.encode()).digest(),'big')))
 S,t,e=orig();n=len(t)
 M=np.vstack([np.ones(n),rng.multinomial(n,np.full(n,1./n),B)])
 # Day-specific censor survival, deaths first, estimated within every draw.
 dates,ix=np.unique(t,return_inverse=True)
 hist=np.eye(len(dates))[ix]
 later=M.sum(1)[:,None]-np.cumsum(M@hist,axis=1)
 cens=M@((~e)[:,None]*hist)
 rate=np.divide(cens,later+cens,where=later+cens>0,out=np.zeros_like(later))
 gright=np.cumprod(1-rate,axis=1)
 gleft=np.column_stack([np.ones(B+1),gright[:,:-1]])
 cases=np.flatnonzero(e & (t<=max(days)))
 G=gleft[:,ix[cases]]
 valid=t[cases,None]<t
 w=np.divide(M[:,cases],G**2,where=G>0,out=np.zeros_like(G))
 den=w*(M@valid.T.astype(float))
 credit=[]
 for scores in S:
  u=scores[cases,None]-scores
  cr=(u>1e-8)+.5*(np.abs(u)<=1e-8)
  credit.append(w*(M@(cr*valid).T))
 prev=pd.read_csv(R/'a79/a81/results/pairs.csv').query('clock=="same"').set_index(['q','contrast'])
 out=[]; err=[]
 for q in days:
  sel=t[cases]<=q
  gq=gright[0,dates<q][-1] if any(dates<q) else 1.
  d=den[:,sel].sum(1)
  for key,(a,b) in pairs.items():
   z=np.divide((credit[a]-credit[b])[:,sel].sum(1),d,where=d>0,out=np.full(B+1,np.nan))
   for j in range(11):
    ii=np.repeat(np.arange(n),M[j].astype(int))
    z2=ipcw(t[ii],e[ii],S[a,ii],S[b,ii],q)[1]
    assert np.isclose(z[j],z2,atol=1e-11,rtol=0,equal_nan=True)
    err.append(abs(z[j]-z2))
   row=prev.loc[(q,key)]
   assert np.isclose(z[0],row.ipcw,atol=1e-11,rtol=0)
   keep=z[1:][np.isfinite(z[1:])]
   assert len(keep)>=.95*B and (t>q).any() and gq>=.10 and d[0]>0
   lo,hi=np.quantile(keep,[.025,.975],method='linear')
   out.append(dict(day=q,contrast=key,n=n,deaths=int(sel.sum()),withdrawals=int(row.m),ipcw=row.ipcw,lower95=lo,upper95=hi,valid_draws=len(keep),planned_draws=B,G_left_q=gq,scope='post_hoc_fixed_score_percentile',joint_lo=row.joint_lo,joint_hi=row.joint_hi,sep_lo=row.sep_lo,sep_hi=row.sep_hi))
 df=pd.DataFrame(out); assert len(df)==12
 df.to_csv(dest/'Rotterdam_IPCW95_posthoc.csv',index=False,float_format='%.16g')
 (dest/'interval_checks.json').write_text(json.dumps(dict(seed_text=seed,seed_protocol='SHA256 UTF-8, unsigned big endian, PCG64',estimator='A71 square-left IPCW',score_sha256=hashlib.sha256(S.tobytes()).hexdigest(),independent_expanded_counts=len(err),max_absolute_difference=float(np.nanmax(err)),numpy=np.__version__,valid_min=int(df.valid_draws.min())),indent=2)+'\n')
 print(df[['day','contrast','ipcw','lower95','upper95','valid_draws']].to_string(index=False))
if __name__=='__main__':run()
