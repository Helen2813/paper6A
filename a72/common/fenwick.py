"""Independent O(n log n) full-data checker. Later subjects are already in the tree."""
import numpy as np
def full(y,A,B,h):
 n=len(y);idx=y.argsort();v=y[idx]
 ends=np.r_[0,np.flatnonzero(np.diff(v))+1,n]
 g=np.diff(ends);mask=(v[ends[:-1]]<=h)
 den=int((g[mask]*(n-ends[1:][mask])).sum())
 ties=int((g[mask]*(g[mask]-1)//2).sum())
 if not den: return None,0,ties
 def credit(x):
  r=x.argsort();xs=x[r]
  # Full rankings contain no tied scores unless handled explicitly below.
  rank=np.empty(n,int);rank[r]=np.arange(n)
  if np.any(np.diff(xs)<=1e-8):
   left=np.arange(n);right=left.copy()
   a=b=0
   for k,w in enumerate(xs):
    while w-xs[a]>1e-8:a+=1
    while b<n and xs[b]-w<=1e-8:b+=1
    left[k]=a;right[k]=b
   l=left[rank[idx]].tolist();r=right[rank[idx]].tolist()
  else:l=r=rank[idx].tolist()
  ranks=(rank[idx]+1).tolist()
  tree=[0]*(n+1);s=0
  def prefix(j):
   val=0
   while j:
    val+=tree[j];j&=j-1
   return val
  for a,b,yes in reversed(list(zip(ends[:-1].tolist(),ends[1:].tolist(),mask.tolist()))):
   if yes:
    if l is r:
     for i in range(a,b):s+=2*prefix(l[i])
    else:
     for i in range(a,b):s+=prefix(l[i])+prefix(r[i])
   for k in range(a,b):
    j=ranks[k]
    while j<=n:
     tree[j]+=1;j+=j&-j
  return s
 return (credit(A)-credit(B))/(2*den),den,ties
