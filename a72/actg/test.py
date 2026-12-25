import numpy as np
from trial import trial
from models import loss_fn,rng
import pandas as pd
from scipy.optimize import check_grad
g=rng('fixture')
t=np.arange(30)//3;e=g.random(30)<.4;f=loss_fn(t,e)
assert check_grad(lambda x:f(x)[0],lambda x:f(x)[1],g.normal(size=30))<1e-5
n=2139
d=pd.DataFrame({x:g.uniform(1,5,n) for x in 'age cd40 cd80 wtkg karnof symptom str2 hemo homo drugs oprior z30 zprior preanti strat race gender'.split()})
d['treat']=g.integers(0,2,n);d['days']=g.integers(3,1400,n);d['cens']=(g.random(n)<.4).astype(int)
c=trial(d,999)
assert len(c[2])==9
print('Technical complete harness and gradient PASS')
