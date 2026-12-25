import numpy as np, itertools as it, json, random,sys
from collections import Counter
from types import SimpleNamespace
from concurrent.futures import ProcessPoolExecutor
import last,search,separate
def task(j):
 r=random.Random(839713+j)
 n=r.randint(4,9);h=r.randint(2,6)
 t=np.array([1,h+1,0]+[r.randrange(h+2) for _ in range(n-3)])
 e=np.array([True,True,False]+[bool(v and r.randrange(3)==1) for v in t[3:]])
 U=np.where((~e)&(t<h))[0]
 if len(U)>5:return Counter(skipped=1),{}
 S=np.array([r.choices([0.,1.e-8,-1.e-8,2.e-8,np.nextafter(1e-8,2.),1.,-1.,2.],k=n) for _ in range(3)])
 if j%11==0:S[1]=S[0]
 if j%13==0:S[2]=-S[0]
 # independent raw pair enumeration, no solver formulas
 T=list(it.product(*[([int(v)] if b else list(range(v+1,h+1))+[max(v+1,h+1)]) for v,b in zip(t,e)]))
 X=np.asarray(T);K=(X[:,U]<=h).sum(1);m=len(U)
 def credits(X):
  cs=np.zeros((3,len(X)),int);d=np.zeros(len(X),int)
  for a,b in it.combinations(range(n),2):
   for i,l in [(a,b),(b,a)]:
    ix=(X[:,i]<X[:,l])&(X[:,i]<=h)
    d+=ix
    for z,sc in enumerate(S):
     gap=float(sc[i])-float(sc[l])
     cs[z]+=ix*(1 if abs(gap)<=1e-8 else 2 if gap>0 else 0)
  assert min(d)>0
  return cs,d
 C,D=credits(X);stat=Counter(cases=1,calendars=len(X));examples={}
 A,B,R=C
 for s in (-1,1):
  u,v,lo,hi=separate.bound(t,e,S[0],h,s)
  assert np.all(s*(A-D)<=v[K]) and np.all((D>=lo[K])&(D<=hi[K]))
  assert np.all((s*(A-D))*u.denominator<=2*D*u.numerator)
  stat['single']+=1
 obj=search.Audit(('x',h-1,t-e,e,S,['a','b','c'],'same'),SimpleNamespace(clock='same',cohort='x',q=h-1,n=n,m=m,events=int(sum(e&(t<=h))),model='a',mixture_k=0,witness_k=np.inf))
 for k in range(m+1):
  ok=(K==k)&(A>=B)&(A>=R)
  for wt in (0,1,33,50,99,100):
   no,_=search.certify(obj,k,wt,cap=1 if j%3==0 else 200)
   if no:assert max((wt*(A-B)+(100-wt)*(A-R))[K==k])<0 and not ok.any()
   stat['three']+=1
 for p in (-2,-1,0,1,2):
  s=1 if (j+p)%2 else -1
  direct=100*s*(A-B)-2*p*D
  opt=np.array([max(direct[K==k]) for k in range(m+1)])
  args=t,e,S[0],S[1],h,s,p
  lb,ub,w,count=last.run(*args,cap=-1 if j%4==0 else -5000)
  assert np.all((lb<=opt)&(opt<=ub))
  W=np.stack([w(k) for k in range(m+1)])
  assert np.all(W[:,e]==t[e]) and np.all(W[:,~e]>t[~e]) and np.all((W[:,U]<=h).sum(1)==np.arange(m+1))
  (L,M,_),den=credits(W)
  assert np.array_equal(100*s*(L-M)-2*p*den,lb)
  stat['per_k']+=m+1
  for cut in ([0,1] if not p else [int(p>0)]):
   def idx(arr):return next((i for i,v in enumerate(arr) if v>=cut),m+1)
   assert idx(ub)<=idx(opt)<=idx(lb)
   stat['thresholds']+=1
   if idx(ub)!=idx(lb):
    stat['open_fast']+=1
    examples['open']=[j,t.tolist(),e.tolist(),S.tolist(),h,s,p,cut,idx(ub),idx(opt),idx(lb)]
   for k in range(1,m+1):
    for mode in (range(6) if j%10==0 else [j%6]):
     upper,_,cap=last.test82(*args,k,mode,cut,1 if j%7==0 else 5000)
     assert upper>=opt[k]
     stat['tight']+=1;stat['caps']+=cap
    if p>0 and j%6==0:
     surviving=set(map(tuple,last.subs(*args,k)))
     for sub in it.combinations(range(m),k):
      val=max(direct[(K==k)&(X[:,U[list(sub)]]<=h).all(1)])
      assert val<1 or sub in surviving
      stat['subsets']+=1
      if sub in surviving and j%12==0 and sub==min(surviving):
       res=last.dual(*args,k,np.array(sub))
       assert res['excluded']==(val<1)
       if val>=1:assert res['retained_max']==val
       stat['filtered']+=1
 return stat,examples
if __name__=='__main__':
 c=Counter();ex={}
 with ProcessPoolExecutor(6) as pool:
  for a,b in pool.map(task,range(3600),chunksize=6):
   c.update(a)
   for key in b:ex.setdefault(key,b[key])
 print(json.dumps(dict(counters=c,examples=ex),indent=2))
