"""Discrete-day IPCW diagnostics on held-out patients. All rows use fixed predictions."""
import numpy as np
from layout import seed
from independent import ipcw
from models import PAIRS
DAYS=(365,730,1095,1825)
def groups(k,org,nb=1999,ng=999):
 n=len(org);base=np.ones((1,n))
 reps=np.random.default_rng(seed(k,'boot')).multinomial(n,np.ones(n)/n,nb)
 ids,w=np.unique(org,return_inverse=True);m=len(ids)
 gr=np.random.default_rng(seed(k,'groupboot')).multinomial(m,np.ones(m)/m,ng)[:,w]
 return np.vstack([base,reps,gr]),nb
def credit(a,b):
 d=a[:,None]-b[None,:]
 return .5+.5*((d>1e-8).astype(float)-(d< -1e-8))
def interval(v):
 r=v[np.isfinite(v)]
 if len(r)<.95*len(v):return (np.nan,np.nan,len(r))
 return (*np.quantile(r,[.025,.975]),len(r))
def rows(k,t,e,sc,org,nb=1999,ng=999):
 W,B=groups(k,org,nb,ng)
 ev=np.where(e&(t<=max(DAYS)))[0];M=len(W)
 days,idx=np.unique(t,return_inverse=True);hist=np.eye(len(days))[idx]
 cens=W@((~e)[:,None]*hist)
 total=W@hist;later=total.sum(axis=1)[:,None]-np.cumsum(total,axis=1)
 # G after the day assuming events precede withdrawals, and G before.
 def km(at,c):
  return np.cumprod(1-np.divide(c,at,out=np.zeros_like(c),where=at>0),axis=1)
 ga=km(later+cens,cens);gp=np.column_stack((np.ones(M),ga[:,:-1]))
 # Alternate ordering with withdrawals first.
 gf=km(later+total,cens)
 at=idx[ev];wt=W[:,ev]
 def pre(x):
  return np.divide(wt,x,out=np.zeros_like(wt),where=x>0)
 base=pre(gp[:,at]**2)
 prod=pre((gp*ga)[:,at])
 start=pre(gf[:,at]**2)
 L=t[None,:]>t[ev,None];incl=L|((t[None,:]==t[ev,None])&(~e[None,:]))
 partners=W@L.T.astype(float);pincl=W@incl.T.astype(float)
 def curve(v,wt):
  h=np.column_stack([(t[ev]<=q) for q in DAYS])
  return (v*wt)@h
 def ratio(v,r):
  return np.divide(v,r,out=np.full_like(v,np.nan),where=r>0)
 den=curve(partners,base);denprod=curve(partners,prod);denstart=curve(partners,start);denincl=curve(pincl,base)
 raw=curve(partners,wt)
 table={}
 for s,z in sc.items():
  a=credit(z[ev],z)
  w=W@(L*a).T
  table[s]=dict(uno=ratio(curve(w,base),den),product=ratio(curve(w,prod),denprod),
    withdrawal_first=ratio(curve(w,start),denstart),include_censored=ratio(curve(W@(incl*a).T,base),denincl),
    unweighted=ratio(curve(w,wt),raw))
 result={}
 for name,(m1,m2) in PAIRS.items():
  for l,q in enumerate(DAYS):
   prod0,uno0,count=ipcw(t,e,sc[m1],sc[m2],q)
   assert count==raw[0,l]
   g0=gp[0,days==q][0] if q in days else (ga[0,days<q][-1] if min(days)<q else 1.)
   item={'type':k,'pair':name,'day':q,'raw_pairs':count,'G_left':g0,'C_A':table[m1]['uno'][0,l],'C_B':table[m2]['uno'][0,l]}
   for met,allv in table[m1].items():
    vals=allv[:,l]-table[m2][met][:,l]
    item[met]=vals[0]
    if met!='unweighted':
     lo,hi,n=interval(vals[1:B+1])
     item.update({met+'_l':lo,met+'_u':hi,met+'_valid':n})
     if met=='uno':
      g,h,ngrp=interval(vals[B+1:])
      item.update(group_l=g,group_u=h,group_valid=ngrp)
   assert np.allclose([prod0,uno0],[item['product'],item['uno']],rtol=0,atol=1e-11,equal_nan=True)
   support=bool((t>q).any() and g0>=.10 and count>0 and item['uno_valid']>=.95*B)
   item['support_ipcw']=int(support)
   item['nominal_dir']=(int(item['uno_l']>0)-int(item['uno_u']<0)) if support else 0
   item['group_dir']=(int(g>0)-int(h<0)) if support else 0
   result[name,q]=item
 return result
