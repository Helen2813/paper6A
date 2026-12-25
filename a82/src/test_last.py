from last import *
import json
rng=np.random.default_rng(17082);schedules=histories=checks=sweeps=0
# Random restricted calendars with arbitrary holes in the date sets.
for case in range(460):
 n=int(rng.integers(1,8));h=int(rng.integers(1,6));tie=int(rng.choice([-4,-2,0,2,4]))
 G=rng.integers(-500,501,(n,h));v=rng.integers(-100,101,(n,n));R=v-v.T
 allowed=rng.random((n,h))<.55;allowed[np.arange(n),rng.integers(0,h,n)]=True
 best=-10**12
 for d0 in itertools.product(*[np.flatnonzero(row) for row in allowed]):
  d=np.array(d0);gap=d[None,:]-d[:,None]
  tot=(R*np.sign(gap)+tie*(gap==0)).sum()-tie*n
  assert tot%2==0
  best=max(best,G[np.arange(n),d].sum()+tot//2);schedules+=1
 assert dp(G,R,tie,allowed)[0]==best
 sweeps+=1
# For complete small cases every genuinely winning subset must survive the screen.
for case in range(95):
 n=int(rng.integers(4,8));h=int(rng.integers(1,5))
 t=rng.integers(0,h+1,n);e=(t>0)&(rng.random(n)<.5)
 e[:3]=[1,1,0];t[:3]=[1,h+1,0]
 a,b=rng.choice([0.,-1.e-8,1.e-8,2.e-8,-1.,1.,2.],size=(2,n))
 U=np.flatnonzero(~e&(t<h));m=len(U)
 p=int(rng.integers(1,3));direction=int(rng.choice([-1,1]));k=int(rng.integers(1,m+1))
 ar=t,e,a,b,h,direction,p,k
 sets=subs(*ar)
 for chosen in itertools.combinations(range(m),k):
  ix=U[list(chosen)];mx=-10**12
  for d0 in itertools.product(*[range(t[i]+1,h+1) for i in ix]):
   y=np.where(e,t,h+1).astype(float);y[ix]=d0
   gap,den=direct(y,a,b,h);mx=max(mx,direction*100*round(2*gap*den)-2*p*den)
   histories+=1
  present=any(tuple(ss)==chosen for ss in sets)
  assert present or mx<=0
  if present and checks<60:
   r=dual(*ar,np.array(chosen))
   assert (mx<=0)==r['excluded']
   if mx>0:assert r['retained_max']==mx
   checks+=1
print(json.dumps(dict(sweeps=sweeps,schedules=schedules,subset_histories=histories,filtered_dp=checks)))
