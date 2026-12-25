"""Fit the precommitted models without reading the endpoint columns of test rows."""
import os,sys,hashlib,json,numpy as np,pandas as pd
from pathlib import Path
R=Path(os.environ['ROOT']); W=Path(os.environ['WORK']); O=W/'p81';O.mkdir(exist_ok=True)
D=Path(__file__).resolve().parents[1];file=W/'rotterdam.csv'
sys.path[:0]=[str(R/'a71/src'),str(R/'a76/run')]
import models as md
from tools76 import cstats,checkfiles
checkfiles(D/'LOCK80_81.sha')
assert hashlib.sha256(file.read_bytes()).hexdigest()==(D/'a81/DATA.sha').read_text().split()[0]
x=pd.read_csv(file,usecols=['pid','year','age','meno','size','nodes','grade','er','pgr'])
assert len(x)==x.pid.nunique()==2982 and x.notna().all().all() and set(x['size'])=={'<=20','20-50','>50'}
z=x.year.values
cut=min(np.unique(z)[1:],key=lambda yr:(abs(4*(z>=yr).sum()-len(x)),-yr))
tr=z<cut
assert not set(x.pid[tr])&set(x.pid[~tr])
d=pd.read_csv(file,usecols=['pid','dtime','death'],skiprows=lambda j:j!=0 and not tr[j-1])
assert np.array_equal(x.pid[tr],d.pid) and d.death.isin([0,1]).all() and (d.dtime>=0).all() and np.max(abs(d.dtime-d.dtime.round()))<1e-5
T=d.dtime.round().to_numpy(int);E=d.death.to_numpy(bool)
F=np.column_stack([x.age,x.meno,x['size']=='20-50',x['size']=='>50',x.grade,np.log1p(x.nodes),np.log1p(x.er),np.log1p(x.pgr)]).astype(float)
assert np.isfinite(F).all()
def scores(f):
 u=md.standard(f,np.flatnonzero(tr)); out=[]
 for j in (2,6,8):
  b=md.fit([(u[tr,:j],T,E)])
  out.append(u[:,:j]@b)
 return np.ascontiguousarray(out)
s=scores(F)
mut=F.copy();mut[~tr]=12345
assert np.isfinite(s).all() and np.array_equal(s[:,tr],scores(mut)[:,tr])
assert len(set(map(bytes,s[:,~tr])))==3
p=np.ascontiguousarray(s[:,~tr]);sha=hashlib.sha256(p.tobytes()).hexdigest()
(O/'scores.sha').write_text(sha+'  test_scores_float64_C_order\n')
np.savez(W/'scores81.npz',S=p,ids=x.pid.to_numpy()[~tr],tr=tr)
res=[]
for q in (365,730,1095,1825):
 c=cstats(T,E,s[:,tr],q)
 res.append(dict(first_test_year=cut,n_train=tr.sum(),n_test=(~tr).sum(),train_events=E.sum(),q=q,train_to_q=sum(E&(T<=q)),**dict(zip('DPR',c))))
pd.DataFrame(res).to_csv(O/'train.csv',index=False)
print('training done',cut,p.shape,sha)
