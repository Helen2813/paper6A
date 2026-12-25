import numpy as np
q=np.load('raw.npz');x=q['x'];y=q['y'];genes=q['genes']
def screen(x,y):
 a=x.copy()
 for k in np.unique(y):a[y==k]-=np.median(a[y==k],0)
 r=np.corrcoef(a);i,j=np.where(np.triu(r>.85,1))
 print('pairs',len(i),'between',sum(y[i]!=y[j]))
 return np.unique(np.r_[i,j])
keep=np.ones(len(x),bool)
for j in range(10):
 sub=np.where(keep)[0];bad=screen(x[sub],y[sub])
 if not len(bad):break
 keep[sub[bad]]=False
else:raise ValueError
print('remaining',np.unique(y[keep],return_counts=True))
np.savez('matrix.npz',x=x[keep],y=y[keep],genes=genes)
