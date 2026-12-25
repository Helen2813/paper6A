"""Independent pair count by direct enumeration. No clinical data."""
import itertools as I, numpy as np, time
from fractions import Fraction
from budget import upper

def check(t,e,A,B,Q,stat):
    n=len(t);m=sum(1 for u,f in zip(t,e) if not f and u<Q)
    alts=[[u] if f else range(u+1,Q+2) if u<Q else [Q+1] for u,f in zip(t,e)]
    g=lambda x:int(x>1e-8)-int(x< -1e-8)
    D=[[g(float(A[i])-float(A[j]))-g(float(B[i])-float(B[j])) for j in range(n)] for i in range(n)]
    minN=[10**9]*(m+1);maxN=[-10**9]*(m+1)
    den0=False
    for z in I.product(*alts):
        k=sum(1 for h,w in zip(z,e) if not w and h<=Q)
        num=den=0
        for i,h in enumerate(z):
            if h<=Q:
                for j,v in enumerate(z):
                    if h<v:num+=D[i][j];den+=1
        if den:
            frac=Fraction(num,2*den)
            assert (frac>0)==(num>0) and (frac<0)==(num<0)
            stat['defined']+=1
        else:assert num==0;den0=True;stat['undefined']+=1
        minN[k]=min(minN[k],num);maxN[k]=max(maxN[k],num)
    for s in [-1,1]:
        x=upper(t,e,A,B,Q,s).tolist()
        exact=maxN if s>0 else [-v for v in minN]
        assert x[:2]==exact[:2],(x,exact,t,e,Q,A,B)
        assert all(r>=v for r,v in zip(x,exact)),(x,exact,t,e,Q,A,B)
        stat['directed_counts']+=len(x)
        stat['loose_counts']+=sum(r>v for r,v in zip(x,exact))
        k1=next((k for k,v in enumerate(x) if v>0),m+1)
        k0=next((k for k,v in enumerate(exact) if v>0),m+1)
        assert k1<=k0
        stat['strict_lb_slack']+=int(k1<k0)
        stat['directions']+=1

def run():
    stat=dict.fromkeys(['directions','directed_counts','loose_counts','strict_lb_slack','defined','undefined'],0)
    rng=np.random.default_rng(466102)
    for Q in (1,2,3):
        pool=[(i,1) for i in range(1,Q+2)]+[(i,0) for i in range(Q+1)]
        for n in (2,3,4):
            for records in I.combinations_with_replacement(pool,n):
                t,e=map(list,zip(*records))
                for _ in range(5):
                    A,B=rng.integers(0,7,(2,n))*7.5e-9
                    check(t,e,A,B,Q,stat)
    for _ in range(1600):
        n=rng.integers(5,9);Q=int(rng.integers(1,5));e=rng.integers(0,2,n)
        t=rng.integers(0,Q+2,n)+e
        A,B=rng.integers(0,7,(2,n)).astype(float)
        check(t,e,A,B,Q,stat)
    print('PASS',stat)
    n=300;Q=1826
    t=rng.integers(1,Q,n);e=np.zeros(n,int);e[:50]=1
    A,B=rng.normal(size=(2,n))
    tic=time.perf_counter();x=upper(t,e,A,B,Q,-1)
    print('n=300, m=250, Q=1826, seconds per sign',time.perf_counter()-tic)
if __name__=='__main__':run()
