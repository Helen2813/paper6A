"""A80 independent direct pair-count control of the scaled upper certificate."""
import json,math,random
from collections import Counter
from itertools import product,combinations_with_replacement
import numpy as np
from mixture80 import upper80

T=Counter()
def calendars(t,e,h):
    m=sum(not v and d<h for v,d in zip(e,t))
    groups=[[] for _ in range(m+1)]
    choices=[([d] if v else list(range(d+1,h+1))+[h+1]) for v,d in zip(e,t)]
    for dates in product(*choices):
        pairs=[(i,j) for i,x in enumerate(dates) if x<=h for j,y in enumerate(dates) if x<y]
        k=sum((not v) and d<=h for v,d in zip(e,dates))
        groups[k].append(pairs)
    assert all(groups)
    return groups
def credits(s,i,j):
    x=float(s[i])-float(s[j])
    if abs(x)<=1.e-8:return 1
    return 2*int(x>0)
def check(t,e,h,S,groups,symm=False):
    T['score_triples']+=1
    T['event_ties']+=int(len(set(d for d,v in zip(t,e) if v and d<=h))<sum(v and d<=h for d,v in zip(t,e)))
    T['score_ties']+=int(any(len(set(a))<len(a) for a in S))
    value=[]
    for gr in groups:
        row=[]
        for pairs in gr:
            count=[sum(credits(a,i,j) for i,j in pairs) for a in S]
            row.append(count)
            T['calendar_triples']+=1
        value.append(row)
    solutions=[]
    for r in range(5):
        b=upper80(t,e,*S,h,r)
        assert b.dtype==np.int64 and b.shape==(len(groups),)
        if symm:
            assert np.array_equal(b,upper80(t,e,S[0],S[2],S[1],h,4-r))
            T['swap_checks']+=1
        for k,counts in enumerate(value):
            v=max(4*a-r*j-(4-r)*l for a,j,l in counts)
            assert v<=b[k],(t,e,S,h,r,k,v,b)
            if k<=1:assert v==b[k]
            if r in (0,4):assert b[k]%4==0
            T['exact_count_tests']+=1
            T['loose']+=int(v<b[k])
        solutions.append(b)
    return solutions
def main():
    assert __debug__
    # Binary scores, including ties, over all supported unordered n=3 histories at h=2.
    scores=list(product((0,1),repeat=3))
    for cases in combinations_with_replacement([(1,1),(2,1),(3,1),(0,0),(1,0),(2,0)],3):
        t,e=zip(*cases)
        g=calendars(t,e,2)
        if not all(all(group) for group in g):continue
        T['exhaustive_histories']+=1
        for S in product(scores,repeat=3):check(t,e,2,S,g)
    # Random larger cases with calendar ties and score gaps on both sides of 1e-8.
    rng=random.Random(2026122580)
    for j in range(450):
        h=rng.randrange(2,5);n=rng.randrange(4,9)
        e=[1,1]+[rng.randrange(2)for _ in range(n-2)]
        t=[1,h+1]+[rng.randrange(v,h+2) for v in e[2:]]
        while sum((not v) and d<h for d,v in zip(t,e))>4:
            t[next(i for i in range(n) if not e[i] and t[i]<h)]=h
        S=[rng.choices([0.,-1.,2.,0.,1.e-8,0.9e-8,1.1e-8,2.1e-8],k=n) for _ in range(3)]
        check(t,e,h,S,calendars(t,e,h),True)
        T['random_histories']+=1
    # Two proof cases. The withdrawal time in these arrays is zero after encoding.
    for j,(B,C) in enumerate([((2,3,1,4),(2,4,3,1)), ((1,2,4,3),(1,3,2,4))]):
        t=[1,2,0,0];e=[1,1,0,0]
        z=check(t,e,2,[(1,2,3,4),B,C],calendars(t,e,2),True)
        if j==0:
            assert z[0][1]>0 and z[4][1]>0 and list(z[2][:2])==[-20,-4]
        else:assert all(v[1]>=0 for v in z)
        T['examples']+=1
    # Support is a caller precondition for ratios. The numerator is valid even on uninformative histories.
    assert upper80([0,0],[0,0],[0,1],[0,1],[0,1],1,2).tolist()==[0,0,0]
    base=[[1,0],[1,0],[1,2],[1,2],[1,2],2,3]
    for i,x in [(0,[1.,.5]),(0,[0,0]),(1,[1,2]),(2,[math.inf,0]),(3,[0,math.nan]),(4,[1]),(5,0),(5,10001),(6,5),(6,-1),(6,1.5)]:
        z=base[:];z[i]=x
        try:upper80(*z)
        except ValueError:T['bad_inputs']+=1
        else:raise AssertionError(z)
    try:upper80(*([[0]*1501]*5),1,1)
    except ValueError:T['bad_inputs']+=1
    else:raise AssertionError('m cap')
    print(json.dumps(dict(status='PASS',**T),indent=2,sort_keys=True))
if __name__=='__main__':main()
