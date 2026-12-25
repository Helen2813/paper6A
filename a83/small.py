from itertools import product,permutations,combinations
from fractions import Fraction
import json
def find(late):
 for n in [4,5]:
  for h in [2,3]:
   for f in range(1,h+1):
    for c in combinations(range(1,h+1),2):
     for late in [late]:
      if c[-1]+late>h:continue
      for other in product(range(1,h+2),repeat=n-3):
       fixed=(f,)+other
       if len(set(fixed))<2:continue
       Z=[fixed+v for v in product(*[range(x+late,h+2) for x in c])]
       rows=[]
       for a in permutations(range(n)):
        num=[]
        for z in Z:
         pairs=[int(a[i]>a[j]) for i in range(n) for j in range(n) if z[i]<z[j]]
         num.append(Fraction(sum(pairs),len(pairs)))
        rows.append((a,num))
       for a,x in rows:
        for b,y in rows:
         if x[-1]>=y[-1]:continue
         group=[max((v-w,z) for v,w,z in zip(x,y,Z) if sum(d<=h for d in z[-2:])==k) for k in range(3)]
         if group[1][0]>0 and group[2][0]<0:
          return dict(n=n,h=h,events=fixed,withdrawals=c,later=late,A=a,B=b,maximum=[(str(v),z) for v,z in group])
print(json.dumps([find(i) for i in [0,1]],indent=2))
