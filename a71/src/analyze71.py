from prepare import verify,O
import pandas as pd,numpy as np
from weights import DAYS
from models import PAIRS
def sumrow(x):
 valid=x.cert!='unsupported';u=x[valid];nom=u[u.nominal_dir!=0];each=u[u.support_ipcw==1]
 both=(u.cert=='both').sum();ties=(u.cert=='tie').sum()
 nm=(nom.cert_dir==nom.nominal_dir).sum()
 return dict(planned=len(x),N=len(u),winners=(u.cert_dir!=0).sum(),A=(u.cert=='A').sum(),B=(u.cert=='B').sum(),both=both,tie=ties,still_open=(u.cert=='open').sum(),
  eligible_ipcw=len(each),nominal=len(nom),same=nm,opposite=(nom.cert_dir==-nom.nominal_dir).sum(),share=nm/len(nom) if len(nom) else np.nan,
  nominal_both=(nom.cert=='both').sum(),nominal_tie=(nom.cert=='tie').sum(),nominal_open=(nom.cert=='open').sum(),
  group_nonzero=(each.group_dir!=0).sum(),group_same=((each.group_dir!=0)&(each.group_dir==each.cert_dir)).sum(),
  separate_wins=(u.separate_fast_dir!=0).sum(),simple_wins=(u.simple_dir!=0).sum(),A69_wins=(u.A69_dir!=0).sum(),
  width_A70=u.A70_width.mean(),width_sep=u.separate_fast_width.mean(),width_A69=u.A69_width.mean(),width_simple=u.simple_width.mean(),
  width_change=1-u.A70_width.sum()/u.A69_width.sum() if u.A69_width.sum()>1e-12 else np.nan,
  excl_loss=u.exclude_loss.sum(),extra_excl=((u.exclude_loss==1)&(u.A69_lo<=-.02+1e-12)).sum(),
  exact_ready=u.exact_lo.count() if 'exact_lo' in u else 0,
  exact_wins=(u.exact_dir.abs()==1).sum() if 'exact_lo' in u else 0,
  median_lo_gap=u.lowergap.median(),median_hi_gap=u.uppergap.median())
def main():
 verify()
 r=pd.read_csv(O/'comparisons.csv',float_precision='round_trip',keep_default_na=False,na_values=[''])
 c=pd.read_csv(O/'cohorts.csv')
 assert set(r.pair)==set(PAIRS)
 by=[];ctrl=[];types=[]
 for (clock,q),block in r.groupby(['clock','day']):
  x=block[block.control==0];assert len(x)==36
  by.append(dict(clock=clock,day=q,**sumrow(x)))
  for name,b in block.groupby('pair'):ctrl.append(dict(clock=clock,day=q,pair=name,**sumrow(b)))
  for typ,b in x.groupby('type'):types.append(dict(clock=clock,day=q,type=typ,**sumrow(b)))
 pd.DataFrame([dict(clock=cl,day=q,**sumrow(b)) for (cl,q),b in r[(r.control==0)&(~r.type.isin(['thca','lgg']))].groupby(['clock','day'])]).to_csv(O/'sensitivity7.csv',index=False)
 pd.DataFrame(by).to_csv(O/'by_day.csv',index=False)
 pd.DataFrame(ctrl).to_csv(O/'by_pair.csv',index=False)
 pd.DataFrame(types).merge(c,on=['type','day']).to_csv(O/'by_tumour.csv',index=False)
 assert (r.loc[(r.pair=='self')&(r.cert!='unsupported'),'cert']=='tie').all()
 assert (r[r.cert!='unsupported'].A70_dir==r[r.cert!='unsupported'].A69_dir).all()
 r=r[(r.control==0)&(r.clock=='conservative')]
 r[(r.cert!='unsupported')&(r.nominal_dir!=0)].to_csv(O/'nominal.csv',index=False)
 print(pd.DataFrame(by)[['clock','day','planned','N','winners','both','tie','still_open','nominal','same','separate_wins']].to_string(index=False))
if __name__=='__main__':main()
