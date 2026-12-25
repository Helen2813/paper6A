"""Compact checks on the public aggregate results only."""
import pandas as pd,numpy as np
from pathlib import Path
D=Path(__file__).resolve().parents[1]
d=pd.read_csv(D/'results/totals.csv')
assert d.rows.sum()==172800 and d.truth.sum()==158400
assert d.joint.sum()==30811 and d.separate.sum()==13135 and d.cert_error.sum()==0
a=pd.read_csv(D/'results/summary.csv')
a=a[(a.q==1095)&(a.p==60)&(a.mechanism=='outcome')].iloc[0]
assert (a.truth,a.calls,a.wrong,a.alert,a.tp,a.fp,a.fn,a.abs_ipcw_tp_same_count)==(7000,6324,628,4496,625,3871,3,626)
m=pd.read_csv(D/'a80/results/models.csv')
assert len(m)==102 and (m.mixture_k>m.same_k).sum()==5
assert ((m.mixture_k>m.m//10)&(m.same_k<=m.m//10)).sum()==1
assert (((m.mixture_k>m.m)&(m.same_k<=m.m))).sum()==0
t=pd.read_csv(D/'a80/results/ucec.csv')
assert (t.r2<0).all() and len(t)==12 and t.clin_path_RNA_minus_clin.iloc[-1]>0 and t.joint_path_RNA_minus_joint.iloc[-1]>0
p=pd.read_csv(D/'a81/results/pairs.csv')
z=pd.read_csv(D/'a81/results/extra.csv')
for clk in ['same','later']:
 u=p[p.clock==clk];s=z[z.clock==clk]
 assert (s.fast_joint==1).sum()==9 and (s.fast_sep==1).sum()==2
 assert ((s.fast_joint==1)&(s.even_sharp_separate_cannot_sign==1)).sum()==6
 assert u.both.sum()==3 and (u.K0_lo==u.K0_hi).all()
 r=u[(u.contrast=='R-P')&(u.q==1825)].iloc[0]
 assert r.m==114 and r.K0_hi==45 and np.isinf(r.K1_lo) and np.isinf(r.K2_lo)
print('Aggregate checks matched')
