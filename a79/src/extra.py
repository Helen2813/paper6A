"""Post hoc attainable extremes audit. Never evaluate a joint contrast by different calendars."""
from multi import *
from independent import ipcw,direct
checkfiles(D/'EXTRA.sha')
def attainable(t,e,a,h):
 b=np.zeros_like(a);u=(~e)&(t<h);m=int(u.sum())
 p=Problem(t,e,a,b,h,True)
 outer=p.fast()[0];schedules=[z for _,z in comp(t,e,a,b,h)]
 for sig in (1,-1):
  vals=np.full(m+1,-10**12,np.int64);dates=np.zeros((m+1,m),np.int32);cap=np.empty_like(vals)
  nm=lib.path(len(t),h,sig,np.minimum(t,h+1).astype('i'),e.astype('i'),a,b,vals,dates.ravel(),cap)
  assert nm==m
  for k in range(m+1):
   z=np.where(e,t,np.maximum(h+1,t+1));z[u]=np.where(dates[k]==0,h+1,dates[k])
   c,d,_=complete(z,a,b,h);assert round(2*d*sig*c)==vals[k] and (z[u]<=h).sum()==k
   schedules.append(z)
 scores=[]
 for z in schedules:
  assert np.all(z[~e]>t[~e]) and np.array_equal(z[e],t[e])
  scores.append(complete(z,a,b,h)[0])
 l,r=np.argmin(scores),np.argmax(scores)
 for i in (l,r):assert abs(direct(schedules[i],a,b,h)[0]-scores[i])<1e-12
 assert outer[0]-1e-12<=scores[l]<=scores[r]<=outer[1]+1e-12
 ref=p.exact() if p.eligible()=='day_dp' else [np.nan,np.nan]
 if np.isfinite(ref[0]):assert ref[0]-1e-12<=scores[l]<=scores[r]<=ref[1]+1e-12
 return np.array([scores[l],scores[r],*ref])+.5
def run():
 p=pd.read_csv(W/'p81/pairs.csv');results=[]
 for _,q,y,e,S,names,clock in rotterdam():
  h=q+1;t=(y+(e if clock=='same' else 1)).astype(float)
  ix=np.lexsort((S[2],S[1],S[0],e,t))
  t,y,e,S=t[ix],y[ix],e[ix],np.ascontiguousarray(S[:,ix])
  curves=[attainable(t,e,a,h) for a in S]
  for i,j in [(1,0),(2,0),(2,1)]:
   name=names[i]+'-'+names[j]
   z=p[(p.q==q)&(p.clock==clock)&(p.contrast==name)].iloc[0]
   product,c,count=ipcw(y,e,S[i],S[j],q);assert abs(c-z.ipcw)<1.e-12
   a,b=curves[i],curves[j];l=a[0]-b[1];r=a[1]-b[0]
   assert z.sep_lo-1e-12<=l<=r<=z.sep_hi+1e-12
   prob=Problem(t,e,S[i],S[j],h,True)
   prob.fast()
   ref=prob.exact() if prob.eligible()=='day_dp' else [np.nan]*2
   if np.isfinite(ref[0]):assert z.lo-1e-12<=ref[0]<=z.min_seen+1e-12 and z.max_seen-1e-12<=ref[1]<=z.hi+1e-12
   results.append(dict(q=q,clock=clock,contrast=name,product=product,raw_pairs=count,fast_sep=certify([z.sep_lo,z.sep_hi]),fast_joint=certify([z.joint_lo,z.joint_hi]),attained_A_min=a[0],attained_A_max=a[1],attained_B_min=b[0],attained_B_max=b[1],sep_inner_lo=l,sep_inner_hi=r,even_sharp_separate_cannot_sign=int(l<=0<=r),exact_sep_lo=a[2]-b[3],exact_sep_hi=a[3]-b[2],exact_joint_lo=ref[0],exact_joint_hi=ref[1]))
 x=pd.DataFrame(results);x.to_csv(W/'p81/extra.csv',index=False)
 print(x[x.clock=='same'][['q','contrast','fast_sep','fast_joint','sep_inner_lo','sep_inner_hi','exact_joint_lo','exact_joint_hi']].to_string(index=False))
run()
