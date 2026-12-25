from pathlib import Path
import os,numpy as np,pandas as pd,shutil
W=Path(os.environ['WORK']);P=W/'public';P.mkdir(exist_ok=True)
def wr(rows,name):
 f=pd.DataFrame(rows)
 f.to_csv(P/(name+'.csv'),index=False,float_format='%.12g')
 return f
def divide(a,b):return a/b if b else np.nan
def capture(score,truth,n):
 if n==0:return 0.0
 u=np.partition(score,n-1)[n-1];low=score<u;at=score==u
 return truth[low].sum()+truth[at].sum()*(n-low.sum())/at.sum()
def summarize(x):
 good=x[x.true_sign!=0]
 truth=good[good.supported==1]
 v=truth[truth.leader!=0]
 assert v.warning.isna().sum()==0 and v.lo.isna().sum()==0
 miss=(v.true_sign!=v.leader).to_numpy()
 n=len(v);wrong=miss.sum();yes=(v.warning==1).to_numpy();no=(v.warning==0).to_numpy();unk=~(yes|no)
 nf=yes.sum()
 absip=np.abs(v.ip.to_numpy());m=v.m.to_numpy()
 r=v.lo.to_numpy()/np.maximum(1,m);r[m==0]=np.inf
 fifth=n//5
 def count(f):return (truth[f]!=0).sum()
 tp=np.sum(yes&miss)
 mask=good.drop_duplicates(['cohort','q','mechanism','p','draw'])
 return dict(rows=len(x),no_truth=x.truth.isna().sum(),tied_truth=((x.true_sign==0)&x.truth.notna()).sum(),truth=len(good),supported=len(truth),unsupported=len(good)-len(truth),tied_ipcw=len(truth)-n,calls=n,wrong=wrong,wrong_rate=divide(wrong,n),
   separate=count('separate'),joint=count('joint'),intersection=count('inter'),additional=((truth.separate==0)&(truth.inter!=0)).sum(),sep_only_v_joint=((truth.separate!=0)&(truth.joint==0)).sum(),strict_coverage=divide(count('inter'),len(good)),cert_error=((truth.inter!=0)&(truth.inter!=truth.true_sign)).sum(),
   withdrawals=mask.m.sum(),hidden_deaths=mask.lost.sum(),withdrew_frac=divide(mask.m.sum(),mask.n.sum()),mean_sep_width=truth.sw.mean(),mean_joint_width=truth.jw.mean(),
   alert=nf,tp=tp,fp=np.sum(yes&~miss),fn=np.sum(no&miss),tn=np.sum(no&~miss),unclear=unk.sum(),unclear_wrong=np.sum(unk&miss),recall=divide(tp,wrong),ppv=divide(tp,nf),err_when_off=divide(np.sum(no&miss),no.sum()),K_zero=(v.hi==0).sum(),K_bracket=(v.lo<v.hi).sum(),K_impossible=np.isinf(v.lo).sum(),K_open=(np.isfinite(v.lo)&np.isinf(v.hi)).sum(),
   abs_ipcw_tp_same_count=capture(absip,miss,nf),quota=fifth,K_tp_quota=capture(r,miss,fifth),abs_ipcw_tp_quota=capture(absip,miss,fifth))
def tab(x,cols,name):
 res=[]
 for ks,y in x.groupby(cols):
  if not isinstance(ks,tuple):ks=(ks,)
  res.append(dict(**dict(zip(cols,ks)),**summarize(y)))
 return wr(res,name)
shutil.copyfile(W/'base.csv',P/'panels.csv')
x=pd.read_csv(W/'all.csv',float_precision='round_trip')
assert len(x)==172800 and (x.groupby(['cohort','q','pair','p','mechanism']).size()==200).all()
assert x[x.supported==1]['ip'].notna().all() and x[x.supported==0]['ip'].isna().all()
assert (x[x.true_sign!=0].truth.notna()).all()
assert x[(x.supported==1)&(x.true_sign!=0)].eval('lower <= truth + 1e-12 and upper >= truth - 1e-12').all()
cols=['q','p','mechanism']
w=tab(x,cols,'summary')
tab(x,['p','mechanism'],'totals')
tab(x,cols+['cohort'],'per_tumour')
tab(x,cols+['pair'],'per_model')
tab(x,cols+['cohort','pair'],'per_comparison')
tab(x.assign(magnitude=np.where(x.truth.abs()>.02,'large','small')),cols+['magnitude'],'by_truth')
u=x[(x.q==1095)&(x.p==60)&(x.mechanism=='outcome')]
wr([dict(omit=k,**summarize(u[u.cohort!=k])) for k in sorted(u.cohort.unique())],'leave_one_out')
print(w[(w.q==1095)&(w.p==60)].T.to_string())
