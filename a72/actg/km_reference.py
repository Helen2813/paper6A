"""Independent O(n^2) implementation of Komiyama & Matsuda, arXiv:2612.19909v1,
Section 3.1 equations (19)–(24), Theorem 3.1 and Proposition 3.2.
For a single strictly ordered risk score and continuous times. Each score has
its own optimal completion. A separate-difference comparison is generally
conservative. No author software, asymptotic inference, or paper speed claims.
"""
import numpy as np

def _lower(t,e,r,h):
    n=len(t)
    f=np.flatnonzero(e & (t<h))
    f=f[np.argsort(t[f])]
    u=np.flatnonzero(~e & (t<h))
    l=np.flatnonzero(t>=h)
    nf=len(f);m=len(u)
    release=t[f].searchsorted(t[u],side='right')
    # k from 0 to nf denotes a gap after k fixed deaths. The final gap
    # ends at the horizon. Other censored subjects in this gap are available.
    late=int(((r[f,None]>r) & (t[f,None]<t)).sum())
    # Fixed deaths count against every early withdrawal in all-late.
    late+=int(((r[f,None]>r[u])&(t[f,None]>t[u])).sum())
    change=[];placed=[]
    for j,i in enumerate(u):
        high=int((r[i]>r[l]).sum())
        # Fixed deaths after this gap switch order with i.
        flip=np.sign(r[i]-r[f]).astype(int)
        delta=np.r_[flip[::-1].cumsum()[::-1],0]
        blocked=np.bincount(release[r[u]<r[i]],minlength=nf+1)
        forced=np.r_[blocked[::-1].cumsum()[::-1][1:],0]
        scores=high+delta+forced
        # Use latest minimizing gap.
        b=nf-int(np.argmin(scores[release[j]:][::-1]))
        change.append(int(scores[b]));placed.append(b)
    # The paper selects m-k latest cases by increasing post-minus-pre
    # and breaks ties toward higher scores. We select the complementary k.
    order=np.lexsort((r[u],np.asarray(change)))
    num=late+np.r_[0,np.asarray(change,dtype=np.int64)[order].cumsum()]
    k=np.arange(m+1,dtype=np.int64)
    den=nf*(2*n-nf-1)//2 + k*len(l) + k*(2*m-k-1)//2
    assert (den>0).all()
    j=int(np.argmin(num/den))
    # Verify attainability by a direct full ordering. Negative entries
    # denote early-censored subjects assigned a day beyond the horizon.
    gap=np.full(n,-1,dtype=int)
    gap[u[order[:j]]]=np.asarray(placed,dtype=int)[order[:j]]
    before=np.r_[f,u[order[:j]]]
    keys=np.r_[2*np.arange(nf)+1,2*gap[u[order[:j]]]]
    early=before[np.lexsort((r[before],keys))]
    remaining=np.r_[l,u[order[j:]]]
    seq=r[np.r_[early,remaining]]
    assert num[j]==int(np.triu(seq[:len(early),None]>seq,1).sum())
    return int(num[j]),int(den[j])

def bounds(time,event,score,tau=730.):
    """Sharp continuous one-score endpoints. Strict convention T < tau."""
    t,r=np.asarray(time,float),np.asarray(score,float)
    d=np.asarray(event)
    if not (t.ndim==1 and t.shape==r.shape==d.shape and len(t)>=2 and
            np.isfinite([t,r]).all() and np.isfinite(tau) and (t>=0).all() and
            np.isin(d,[0,1]).all() and (t!=tau).all() and
            len(np.unique(t))==len(t) and len(np.unique(r))==len(r)):
        raise ValueError("Finite distinct times, distinct risk values, no horizon tie required")
    e=d.astype(bool)
    if not any(e & (t<tau) & (t<t.max())):raise ValueError("No guaranteed pair")
    a,b=_lower(t,e,r,tau)
    c,g=_lower(t,e,-r,tau)
    return a/b,(g-c)/g

def _test():
    # Check the continuous criterion via all orders of placements and gaps.
    import itertools
    rng=np.random.default_rng(120399)
    checked=0
    for n in range(2,8):
        for _ in range(75):
            t=rng.permutation(np.arange(1,n+1))
            e=rng.random(n)>.5
            r=rng.permutation(n)
            h=rng.integers(1,n+1)+.5
            if not any(e & (t<h) & (t<t.max())):continue
            lo,hi=bounds(t,e,r,h)
            first=np.flatnonzero(e & (t<h))
            hidden=np.flatnonzero(~e & (t<h))
            step=np.sort(t[first])
            values=[]
            for slots in itertools.product(*[range(int((step<t[i]).sum()),len(step)+2) for i in hidden]):
                groups=[hidden[np.array(slots,dtype=int)==q] for q in range(len(step)+1)]
                for orders in itertools.product(*[list(itertools.permutations(g)) for g in groups]):
                    y=t.astype(float)
                    for q,o in enumerate(orders):
                        if o:
                            start=max(max(t[list(o)]),0 if q==0 else step[q-1])
                            end=h if q==len(step) else step[q]
                            y[list(o)]=np.linspace(start,end,len(o)+2)[1:-1]
                    for i,z in zip(hidden,slots):
                        if z==len(step)+1:y[i]=h+1
                    valid=(y[:,None]<h)&(y[:,None]<y)
                    values.append(float((valid&(r[:,None]>r)).sum()/valid.sum()))
            assert (min(values),max(values))==(lo,hi)
            checked+=1
    print('Exact continuous one-score extrema checked against exhaustive orders:',checked)
if __name__=='__main__':_test()
