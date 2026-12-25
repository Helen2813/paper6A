"""Post hoc readable certificate for the A80B result that changed a 10% exclusion."""
from multi import *
cohort,q,y,e,S,names,clock=next(j for j in tcga() if j[0]=='ucec' and j[1]==730)
t=(y+e).astype(float);h=q+1
ix=np.lexsort((S[2],S[1],S[0],e,t));t,e,S=t[ix],e[ix],np.ascontiguousarray(S[:,ix])
u=~e&(t<h);m=int(u.sum());b=m//10;assert g.supported(t,e,h)
a,C,J=S[1],S[0],S[2]
M=np.column_stack([upper80(t,e,a,C,J,h,r)[:b+1] for r in range(5)])
assert np.all(M.min(axis=1)<0)
d=pd.DataFrame(M,columns=['r'+str(i) for i in range(5)])
d.insert(0,'k',np.arange(b+1))
for name,other in [('clin',C),('joint',J)]:
 vals=np.full(m+1,-10**12,np.int64);dates=np.zeros((m+1,m),np.int32);cap=np.empty_like(vals)
 assert lib.path(len(y),h,1,np.minimum(t,h+1).astype('i'),e.astype('i'),a,other,vals,dates.ravel(),cap)==m
 for k in range(b+1):
  z=np.where(e,t,np.maximum(h+1,t+1));z[u]=np.where(dates[k]==0,h+1,dates[k])
  assert np.all(z[~e]>t[~e]) and np.array_equal(z[e],t[e]) and int((z[u]<=h).sum())==k
  for n,s in [('clin',C),('joint',J)]:
   v,N=g.direct(z,a,s,h)
   d.loc[k,name+'_path_RNA_minus_'+n]=v
   if name==n:assert round(2*N*v)==vals[k]
 assert vals[b]>0
d.to_csv(W/'p80/ucec.csv',index=False)
print(d.tail(2).to_string(index=False))
