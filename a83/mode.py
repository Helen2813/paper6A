import numpy as np
from cross import run
x=np.array([1,2,0,1]);e=np.array([1,1,0,0],bool)
lb,ub,w,_=run(x,e,np.array([0.,2.,1.,3.]),np.array([1.,2.,3.,0.]),2,1,0,cap=-100)
print(__debug__,lb.tolist(),ub.tolist())
