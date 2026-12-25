import numpy as np
def comp(y,d,A,B,q):
 h=q or 1.5
 ix=np.where(~d & (y<h))[0];m=len(ix)
 late=y.copy()
 # All times beyond h are equivalent for this estimand. Use unique representatives.
 late[~d]=max(y.max(),h)+np.arange(1,np.sum(~d)+1)
 yield 'late',late
 if not m:return
 def rank(x):return x.argsort(kind='stable').argsort(kind='stable')
 for name,s in [('gap',A-B),('ranks',rank(A)-rank(B))]:
  for sg in [1,-1]:
   u=(rank(-sg*s[ix])+.5)/m
   for w in ([2,3,q] if q else [0]):
    a=late.copy()
    if q:a[ix]=np.maximum(y[ix]+1,h-w+1+np.floor(w*u))
    else:
     b=y[y<h].max()
     a[ix]=b+(h-b)*u
     assert len(np.unique(a[a<=h]))==sum(a<=h)
    assert (a[ix]<=h).all()
    yield f'{name}_{sg}_{w}',a
