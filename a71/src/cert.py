import numpy as np
from variant import Problem,complete
from engine import Problem as Old
from witness import comp
from independent import direct
eps=1.e-12
def inside(u,v):return u[0]-eps<=v[0]<=v[1]<=u[1]+eps
def sign(x):return 1 if x[0]>eps else -1 if x[1]<-eps else 0
def sep(x,y):return x[0]-y[1],x[1]-y[0]
def assess(t,e,A,B,q,clock):
 # Data times are integer days from diagnosis, possibly zero.
 y=t.astype(float)+1
 if clock=='conservative':y[~e]-=1
 else:assert clock=='end'
 h=q+1
 p=Problem(y,e,A,B,h,True)
 n,simple=p.fast()
 o=Old(y,e,A,B,h,True).fast()[0]
 row=dict(clock=clock,early=p.m,known=p.known,exact_mode=p.eligible(),cert='unsupported',cert_dir=0)
 if not p.known:return row
 assert inside(simple,o) and inside(o,n) and sign(n)==sign(o)
 exact=None
 if not p.eligible().endswith('cap'):
  exact=p.exact()
  assert inside(n,exact)
 def single(s):
  a=Problem(y,e,s,np.zeros(len(y)),h,True);v=a.fast()[0]
  # Bounds vs a constant score, shifted back to [0,1].
  def trim(z):return (max(0.,.5+z[0]),min(1.,.5+z[1]))
  return trim(v),trim(a.exact()) if exact is not None else None
 a,ax=single(A);b,bx=single(B)
 sf=sep(a,b);sx=sep(ax,bx) if exact is not None else None
 merge=(max(sf[0],n[0]),min(sf[1],n[1]))
 vals=[]
 for tag,z in comp(y,e,A,B,h):
  assert (z[e]==y[e]).all() and (z[~e]>y[~e]).all() and np.all(z==z.astype(int))
  v,d,_=complete(z,A,B,h)
  assert d>0
  vals.append((v,tag,z))
 mn,t1,z1=min(vals,key=lambda r:r[0]);mx,t2,z2=max(vals,key=lambda r:r[0])
 for v,z in [(mn,z1),(mx,z2)]:
  assert v==direct(z,A,B,h)[0]
 w=(mn,mx)
 assert inside(merge,w)
 if exact is not None:assert inside(merge,exact) and inside(sx,exact) and inside(exact,w)
 if sign(n):answer='A' if sign(n)>0 else 'B'
 elif mn<0<mx:answer='both'
 elif not mn or not mx:answer='tie'
 else:answer='open'
 row.update(cert=answer,cert_dir=sign(n),low_plan=t1,high_plan=t2,plans=len(vals))
 for name,z in [('A70',n),('A69',o),('simple',simple),('separate_fast',sf),('intersect',merge),('exact',exact),('separate_exact',sx),('achieved',w)]:
  if z is None:continue
  row.update({name+'_lo':z[0],name+'_hi':z[1],name+'_dir':sign(z),name+'_width':z[1]-z[0]})
 row.update(lowergap=mn-n[0],uppergap=n[1]-mx,exclude_loss=int(n[0]>-.02+eps))
 if np.array_equal(A,B):assert n==(0.,0.) and w==(0.,0.)
 return row
