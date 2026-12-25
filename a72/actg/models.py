"""Independent Cox / DeepSurv-style implementations for the ACTG design replication."""
import numpy as np,hashlib
from scipy.optimize import minimize
from scipy.special import logsumexp
from independent import ipcw
def seed(*v):
 return int.from_bytes(hashlib.sha256(('p6-a72-actg-r01|'+str(v)).encode()).digest(),'big')
def rng(*v):return np.random.default_rng(seed(*v))
def samp(t,e,n,r):
 # n total, largest remainder proportional allocations over the 3 strata.
 labels=np.where(e,0,np.where(t<840,1,2));rows=[r.permutation(np.where(labels==j)[0]) for j in range(3)]
 d=np.array(list(map(len,rows)))*n/len(t);counts=np.floor(d).astype(int)
 counts[np.argsort(counts-d,kind='stable')[:n-sum(counts)]]+=1
 ind=np.sort(np.concatenate([l[:k] for l,k in zip(rows,counts)]))
 rem=np.setdiff1d(np.arange(len(t)),ind)
 assert len(ind)==n and len(ind)+len(rem)==len(t)
 return ind,rem
def features(d,r=None):
 a,b,c=[d[i].to_numpy(float).copy() for i in ('age','cd40','cd80')]
 if r is not None:
  a+=r.uniform(size=len(a))
  b=r.uniform(np.maximum(0,b-.5),b+.5)
  c=r.uniform(np.maximum(0,c-.5),c+.5)
 x=np.column_stack((np.log1p(b),np.log(np.maximum(.5,c)),a,d.wtkg,d.karnof,d.symptom,d.str2,d.treat==0,d.hemo,d.homo,d.drugs,d.oprior,d.z30,d.zprior,d.preanti,d.strat,d.race,d.gender))
 assert np.isfinite(x).all()
 return x
def loss_fn(t,e):
 o=(-t).argsort(kind='stable');ev=e[o].astype(float)
 ix=np.r_[0,1+np.flatnonzero(np.diff(t[o]))];end=np.r_[ix[1:]-1,len(t)-1];w=np.add.reduceat(ev,ix)
 def loss(r):
  s=r[o];z=np.exp(s-s.max());D=np.cumsum(z)[end]
  val=(w@(np.log(D)+s.max())-ev@s)/w.sum()
  derivative=np.zeros_like(s);u=derivative.copy();u[end]=w/D
  derivative[o]=(z*np.cumsum(u[::-1])[::-1]-ev)/w.sum()
  return val,derivative
 return loss
def normal(x):
 a=x.mean(0);s=x.std(0);return a,np.where(s>1e-10,s,1.)
def cox(x,t,e):
 m,s=normal(x);X=(x-m)/s;objective=loss_fn(t,e)
 def fn(b):
  val,g=objective(X@b)
  return val,X.T@g
 opt=minimize(fn,np.zeros(x.shape[1]),jac=True,method='BFGS',options={'gtol':1e-8,'maxiter':750})
 assert np.max(abs(opt.jac))<1e-5
 return lambda z:((z-m)/s)@opt.x
def neural(x,t,e,width,l2,g,epochs=100):
 m,s=normal(x);X=(x-m)/s;p=X.shape[1];f=loss_fn(t,e)
 w=g.normal(size=(p,width))/np.sqrt(p);b=np.zeros(width);v=g.normal(size=width)/np.sqrt(width)
 theta=[w,b,v];mt=[np.zeros_like(a) for a in theta];vt=[a.copy() for a in mt]
 for step in range(1,epochs+1):
  H=np.tanh(X@w+b);_,d=f(H@v);dh=d[:,None]*v*(1-H*H)
  grads=[X.T@dh+l2*w,dh.sum(0),H.T@d+l2*v]
  for i,h in enumerate(grads):
   mt[i]=.9*mt[i]+.1*h;vt[i]=.999*vt[i]+.001*h*h
   theta[i]-=.01/(1-.9**step)*mt[i]/(np.sqrt(vt[i]/(1-.999**step))+1e-8)
 return lambda z:np.tanh(((z-m)/s)@w+b)@v
def fitted(x,t,e,j):
 a,b=samp(t,e,int(.8*len(t)),rng(j,'inner'))
 grid=[(8,.001),(8,.01),(24,.001),(24,.01)]
 u=[]
 for h,l in grid:
  r=neural(x[a],t[a],e[a],h,l,rng(j,'fit',h))(x[b])
  u.append(ipcw(t[b],e[b],r,r*0,730)[1]+.5)
 h,l=grid[int(np.argmax(u))]
 assert np.isfinite(u).all()
 f=cox(x[:,:2],t,e);g=cox(x[:,:8],t,e);w=neural(x,t,e,h,l,rng(j,'refit',h))
 return (lambda z:[f(z[:,:2]),g(z[:,:8]),w(z)]),[h,l,*u]
