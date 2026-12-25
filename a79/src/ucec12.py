"""UCEC post hoc verification on one calendar. No per-person output.
Deterministic integer weights p,100-p. The original search tried p=0..100
in order of absolute distance to 50 (smaller p first in ties), stopping
at the first common win, p=45. Replay the successful allocation only.
The weight affects search order, never the endpoint or the lower bound.
"""
from multi import *
import json
cohort,q,y,e,S,names,clock=next(j for j in tcga() if j[0]=='ucec' and j[1]==730)
t=(y+e).astype(float);h=q+1
ix=np.lexsort((S[2],S[1],S[0],e,t));t,e,S=t[ix],e[ix],np.ascontiguousarray(S[:,ix])
u=~e&(t<h);m=int(u.sum());b=m//10;assert g.supported(t,e,h)
a,C,J=S[1],S[0],S[2]
M=np.column_stack([upper80(t,e,a,C,J,h,r)[:b+1] for r in range(5)])
assert np.all(M.min(axis=1)<0)
K=12
assert b+1==K
def signw(x):
    gap=x[:,None]-x
    return (gap>1e-8).astype(int)-(gap< -1e-8)
E=np.where(e&(t<=h))[0]
L=np.where((e&(t>h))|(~e&(t>=h)))[0]
U=np.where(u)[0]
D=np.unique(np.r_[t[E],t[E]+1,t[U]+1,h]).astype(int)
D=D[D<=h]
X=np.stack([signw(a)-signw(v) for v in [C,J]],2)
R=X[U][:,U]
G=X[U][:,L].sum(1)[:,None,:]+R.sum(1)[:,None,:]+np.einsum('ijv,jd->idv',X[U][:,E],np.sign(t[E,None]-D).astype(int)+1)
valid=t[U,None]<D
late=np.where(e,t,np.maximum(h+1,t+1))
base=[]
for s in [C,J]:
    v,n=g.direct(late,a,s,h)
    base.append(round(2*n*v))
base=np.array(base)
def save(z,V,tag):
    assert np.all(z[~e]>t[~e]) and np.array_equal(z[e],t[e]) and int((z[u]<=h).sum())==K
    result={'method':tag,'hidden_count':K,'eligible':m}
    dmask=(z[:,None]<=h)&(z[:,None]<z)
    def credit(x):
        gap=(x[:,None]-x)[dmask]
        return int(2*(gap>1e-8).sum()+(np.abs(gap)<=1e-8).sum())
    for j,(label,r) in enumerate([('clin',C),('joint',J)]):
        v,n=g.direct(z,a,r,h)
        assert n==dmask.sum() and n>0
        assert round(2*n*v)==V[j]==credit(a)-credit(r)
        result['delta_'+label]=v
        result['doubled_numerator_'+label]=int(V[j])
        result['comparable_pairs']=int(n)
    print(json.dumps(result,sort_keys=True))
def trial(p,tag):
    use=[];Y=G.copy();V=base.copy();ok=valid.copy()
    for k in range(K):
        scores=p*Y[:,:,0]+(100-p)*Y[:,:,1]
        scores[~ok]=-10**8
        i,j=np.unravel_index(scores.argmax(),scores.shape);d=D[j]
        use.append((i,d));ok[i]=False;V+=Y[i,j]
        Y+=R[:,i,None,:]*np.sign(d-D)[None,:,None]
    if V.min()>=0:
        z=late.copy()
        for i,d in use:z[U[i]]=d
        save(z,V,tag)
    else:raise AssertionError("no common win")

trial(45,"greedy45")
