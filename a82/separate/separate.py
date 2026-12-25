"""A82 post hoc directional bound for a SINGLE score with integer days.
Usage: python3 -B separate.py [PRIVATE_FOLDER] > summary.json
No imports from earlier project code. Details and limits in SEPARATE.md.
"""
import csv, hashlib, itertools, json, sys
from fractions import Fraction
from pathlib import Path
import numpy as np

assert __debug__

def bound(t,event,A,h,sig):
    """Input release is t[i]+1 for censored people. Fixed events use t directly.
    Return upper bound on sig*(C-1/2), per-k upper numerators, Dmin and Dmax.
    Conditions: integer 1<=h<=3000; n<=1500, m<=400, event day>=1.
    """
    t=np.asarray(t); event=np.asarray(event); A=np.asarray(A,dtype=float)
    n=len(t)
    assert A.shape==event.shape==t.shape==(n,) and sig in (-1,1)
    assert 2<=n<=1500 and np.isfinite(A).all() and event.dtype==bool
    assert 1<=h<=3000 and int(h)==h and t.dtype.kind in 'iu' and np.all(t>=0) and np.all(t[event]>=1)
    h=int(h);t=np.minimum(t,h+1).astype(np.int64)
    f=event&(t<=h); u=np.flatnonzero((~event)&(t<h));m=len(u)
    assert f.any() and m<=400
    ell=n-int(sum(f))-m
    age=np.where(f,t,h+1);mask=age[:,None]<age
    d0=int(mask.sum());assert d0>0
    diff=A[:,None]-A
    raw=sig*((diff>1e-8).astype(np.int64)-(diff< -1e-8).astype(np.int64))
    base=int(raw[mask].sum())
    k=np.arange(m+1,dtype=np.int64)
    max_tie=int(np.unique(t[f],return_counts=True)[1].max())
    dh=d0+k*ell+k*(m-k)+k*(k-1)//2
    dl=np.maximum(1,dh-k*(k-1)//2-k*max_tie)
    # There must be at least one permanent comparison for every ratio.
    assert np.any(t[event]>t[f].min()) or np.any(t[~event]>=t[f].min())
    day=np.arange(1,h+1,dtype=np.int64)
    w=raw[u];rel=t[u]+1
    g=w[:,~f].sum(1)[:,None]+w[:,f]@(1+np.sign(t[f,None]-day))
    g[rel[:,None]>day]=-10**12
    outgoing_negative=w[:,u]<0
    price=outgoing_negative*(1+np.sign(rel[None,:]-rel[:,None]))
    refunds=price.sum(0)
    selected_refund=np.zeros(m,np.int64)
    total=0
    prefix=np.argsort(-g.max(1),kind='stable')
    upper=np.full(m+1,10**12,np.int64)
    for j in [-1,*prefix]:
        if j!=-1:
            g[outgoing_negative[:,j]]-=1+np.sign(rel[j]-day)
            selected_refund[j]=refunds[j]
            total+=int(refunds[j])
        pay=g.max(1)-selected_refund
        now=base+k*(k-1)//2+total+np.r_[np.int64(0),np.sort(pay)[::-1].cumsum()]
        upper=np.minimum(now,upper)
    assert upper[0]==base
    ratios=[Fraction(int(s),2*int(d)) for s,d in zip(upper,np.where(upper>=0,dl,dh))]
    return max(ratios),upper,dl,dh

def test():
    rng=np.random.default_rng(20261224)
    trials=calendars=counts=small_ties=0
    for _ in range(1600):
        n=int(rng.integers(3,9));h=int(rng.integers(1,5))
        t=rng.integers(0,h+2,n);e=rng.integers(0,2,n).astype(bool);t[e]=np.maximum(t[e],1)
        t[0]=1;e[0]=True;t[1]=h+1;e[1]=False
        if _%3==1:
            e[2:]=False;t[2:]=rng.integers(0,h,n-2)
        A=rng.integers(0,4,n)+rng.integers(0,3,n)*1.e-8
        U=np.flatnonzero((~e)&(t<h))
        comps=list(itertools.product(*(range(t[i]+1,h+2) for i in U)))
        z=np.tile(np.where(e,t,h+1),(len(comps),1));z[:,U]=comps
        k=(z[:,U]<=h).sum(1)
        d=np.zeros(len(comps),int);num=np.zeros(len(comps),int)
        for i,j in itertools.permutations(range(n),2):
            good=(z[:,i]<=h)&(z[:,i]<z[:,j]);d+=good
            if abs(A[i]-A[j])<=1.e-8:
                small_ties+=1
            elif A[i]>A[j]:num+=good
            else:num-=good
        assert np.all(d>0)
        for sig in (1,-1):
            x,b,dl,dh=bound(t,e,A,h,sig)
            assert np.all(sig*num<=b[k]) and np.all(dl[k]<=d) and np.all(d<=dh[k])
            assert np.all(sig*num*x.denominator<=2*d*x.numerator)
            for j in [0,1]:
                if np.any(k==j):assert b[j]==(sig*num[k==j]).max()
            counts+=len(b)
        trials+=1;calendars+=len(comps)
    return dict(cases=trials,calendars=calendars,signed_counts=counts,ordered_score_ties=small_ties)

def check(root):
    datafile=root/'rotterdam.csv'
    assert hashlib.sha256(datafile.read_bytes()).hexdigest()=='62703670d3be5d49c5476fb7131b020bdca9f1c25bb4522fd6abe8f9dab61f1b'
    data=np.load(root/'scores81.npz')
    assert hashlib.sha256(data['S'].tobytes()).hexdigest()=='96d472a6102c2c6578cb989f776055ca1565cfa5ec07102618e34dc3e862e197'
    with datafile.open() as f:rows=[r for r in csv.DictReader(f) if int(r['year'])>=1991]
    assert len(rows)==723 and np.array_equal([int(r['pid']) for r in rows],data['ids'])
    y=np.array([int(r['dtime']) for r in rows]);e=np.array([r['death']=='1' for r in rows])
    S=data['S'];out=[]
    for name,t in [('same',y+e),('later',y+1)]:
        mx=Fraction(1,2)+bound(t,e,S[0],1826,1)[0]
        mn=Fraction(1,2)-bound(t,e,S[2],1826,-1)[0]
        assert mn>mx
        out.append(dict(clock=name,D_max_upper=str(mx),R_min_lower=str(mn),
            D_upper=float(mx),R_lower=float(mn),gap_lower_fraction=str(mn-mx),gap_lower=float(mn-mx)))
    return out

if __name__=='__main__':
    out=dict(technical=test())
    if len(sys.argv)>1:out['rotterdam']=check(Path(sys.argv[1]))
    print(json.dumps(out,indent=2))
