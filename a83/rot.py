from pathlib import Path
import numpy as np, pandas as pd,json,os
d=Path(os.environ['WORK'])
test=pd.read_csv(d/'rotterdam.csv').query('year>=1991')
data=np.load(d/'scores81.npz');assert np.array_equal(test.pid,data['ids'])
S=data['S'];e=test.death.to_numpy(bool);t=test.dtime.to_numpy(int)
Y=S[:,:,None]-S[:,None,:];R=(Y>1e-8).astype(int)-(Y< -1e-8)
# Test C>=.6 or C<=.6 by a linear integer objective, common multiplier 10D.
def upper(raw,q,late,const):
 u=np.where(~e & (t+late<=q))[0];m=len(u);r=t[u]+late
 f=np.where(e & (t<=q))[0];z=np.where(e&(t<=q),t,q+1)
 base=(raw+const)[z[:,None]<z].sum()
 days=np.unique(np.r_[r,r+1,t[f],t[f]-1,t[f]+1,q]);days=days[(days>0)&(days<=q)]
 # direct contributions vs fixed, including the change in denominator
 B=raw[u][:,z>q].sum(1)[:,None]+raw[u][:,f]@(1+np.sign(t[f,None]-days))
 B-=const*(t[f,None]==days).sum(0)
 B[days<r[:,None]]=-10**9
 best=10**12
 # edge: raw if earlier, -raw if later, -const if tied
 cap=max(int(abs(raw).max()),-const)
 # deduct losses if other must be later or coincident; charge one side only
 k=np.arange(m+1)
 fixed=base+const*k*(len(t)-len(f)-k)+(cap+const)*k*(k-1)//2
 refund=np.zeros(m,int)
 out=fixed+np.r_[0,np.sort(B.max(1))[::-1].cumsum()]
 for j in np.argsort(-B.max(1),kind='stable'):
  v=raw[u,u[j]]
  def charge(day):
   return np.where((v[:,None]<0)&(day<=r[j]),cap-np.where(day==r[j],np.maximum(v[:,None],-const),v[:,None]),0)
  B-=charge(days)
  refund[j]=charge(r[:,None]).sum()
  out=np.minimum(out,fixed+refund.sum()+np.r_[0,np.sort(B.max(1)-refund)[::-1].cumsum()])
 return int(out.max())
# independent explicit dates with ordered early insertions, recompute C on common observed dates
def examples(q,l,ix,direction):
 u=np.where(~e&(t+l<=q))[0]
 f=np.where(e&(t<=q))[0]
 z=np.where(e&(t<=q),t,q+1)
 val=[]
 for strategy in [0,1,2]:
  order=u[np.argsort(-direction*S[ix,u])]
  for k in range(len(u)+1):
   a=order[:k];zz=z.copy()
   zz[a]=np.maximum(t[a]+l,np.arange(k)+1)
   if strategy==1:zz[a]=np.maximum(t[a]+l,q-k+1+np.arange(k))
   if strategy==2:zz[a]=np.maximum.accumulate(zz[a])
   y=np.r_[f,a];mask=zz[y,None]<zz
   val.append(.5+.5*R[ix,y][mask].mean())
 return max(val) if direction>0 else min(val)
def joint_examples(q,l,i,j):
 u=np.where(~e&(t+l<=q))[0];f=np.where(e&(t<=q))[0];z=np.where(e&(t<=q),t,q+1)
 H=R[i]-R[j];a=H[u][:,z>q].sum(1)+2*(H[u][:,f]*(t[f]>t[u,None]+l)).sum(1)
 values=[]
 for sg in [1,-1]:
  order=u[np.argsort(sg*a)]
  for k in range(len(u)+1):
   p=order[:k];zz=z.copy();zz[p]=t[p]+l
   y=np.r_[f,p];values.append(int(H[y][zz[y,None]<zz].sum()))
 return min(values),max(values)
out=[]
for l in [0,1]:
 for q in [365,730,1095,1825]:
  low=[examples(q,l,i,-1) for i in range(3)]
  hi=[examples(q,l,i,1) for i in range(3)]
  for i,j in [(1,0),(2,0),(2,1)]:
   joint=upper(R[j]-R[i],q,l,0)
   sep=low[i]-hi[j]
   thresholds=None
   both=None
   if sep>=0:
    thresholds=[upper(5*R[j],q,l,-1),upper(-5*R[i],q,l,1)]
   if joint>=0:both=joint_examples(q,l,i,j)
   out.append(dict(later=l,q=q,pair='DPR'[i]+'-'+'DPR'[j],joint_max=int(joint),separate_example=sep,separator=thresholds,both=both))
print(json.dumps(out,indent=2))
for l in (0,1):
 cases=[x for x in out if x['later']==l]
 assert len(cases)==12 and sum(x['joint_max']<0 for x in cases)==9
 assert sum(x['separator'] is not None for x in cases)==3
 for x in cases:
  if x['separator']:assert max(x['separator'])<0
  if x['both']:assert x['both'][0]<0<x['both'][1]
