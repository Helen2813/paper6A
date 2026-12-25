import itertools,unittest
import numpy as np
from jointc84 import threshold
class Tests(unittest.TestCase):
 def test_four(self):
  for ix in itertools.permutations(range(4)):
   x,e,a,b=np.array([[1,2,1,2],[1,1,0,0],[1,2,3,0],[0,2,1,3]])[:,ix]
   r=threshold(x,e,a,b,2)
   self.assertEqual((r.status,r.lower,r.upper,r.witness_delta),('exact',1,1,.2))
 def test_validation(self):
  self.assertEqual(threshold([0,0],[0,0],[1,0],[0,1],2).status,'unsupported')
  for v in ([-1,0],[0,.5],[1,float('nan')]):
   with self.assertRaises(ValueError):threshold(v,[1,0],[1,0],[1,0],1)
 def test_tie(self):
  args=([1,2],[1,1],[1,2],[1,2],2)
  self.assertEqual(threshold(*args).status,'impossible')
  self.assertEqual(threshold(*args,loss=True).upper,0)
 def test_grid(self):
  g=np.random.default_rng(84021)
  for _ in range(200):
   t=np.r_[1,4,g.integers(0,4,3)]
   e=np.array([1,1,0,0,0])
   a,b=g.integers(-2,3,(2,5))
   for same in (True,False):
    exact=[]
    for v in itertools.product(*(range(i+int(not same),5) for i in t[2:])):
     z=[1,4,*v];pairs=[(i,j) for i in range(5) for j in range(5) if z[i]<z[j]]
     def credit(x):return sum(int(np.sign(x[i]-x[j])) for i,j in pairs)
     exact.append((sum(i<=3 for i in v),credit(b)-credit(a),len(pairs)))
    for p in (0,1,2):
     for loss in (True,False):
      k=min((i for i,m,n in exact if 100*m+(1 if loss else -1)*2*p*n>=int(not loss)),default=99)
      r=threshold(t,e,a,b,3,same_day=same,margin=p/100,loss=loss)
      self.assertLessEqual(99 if r.lower is None else r.lower,k)
      self.assertLessEqual(k,99 if r.upper is None else r.upper)
if __name__=='__main__':unittest.main()
