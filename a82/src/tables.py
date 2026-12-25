"""Assemble A82 from the preserved stages. No patient-level input."""
from pathlib import Path
import json,pandas as pd,numpy as np,sys
root=Path(__file__).resolve().parents[1];R=root/'results'
out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
a=pd.read_csv(R/'detail.csv');q=pd.read_csv(R/'refined.csv',index_col=0)
assert len(q)==22 and set(a.index[a.lo<a.hi])==set(q.index) and np.all(a.loc[q.index,'lo']<=q.lo_new)
a['stage']='direct+inherited'
a.loc[q.index,'lo']=q.lo_new;a.loc[q.index,'stage']='slack'
left=a[a.lo<a.hi]
assert len(left)==1
j=left.iloc[0]
assert (j.cohort,j.day,j.pair,j.clock,j.task,j.margin,j.lo,j.hi)==('blca',1095,'clin_vs_RNA','conservative','reverse',.02,40,41)
c=json.loads((R/'last.json').read_text())
assert c['excluded'] and c['remaining']==1 and c['checks'][0]['retained_max']<=0
a.loc[left.index,'lo']=41;a.loc[left.index,'stage']='calendar'
assert len(a)==1728 and a.lo.eq(a.hi).all() and a.hi.eq(a.witness_k).all()
a['K']=a.hi;a['fraction']=a.K/a.m
assert (a.m>0).all()
a['at10']=np.where(10*a.K<=a.m,'yes','no')
a['panel']=np.where(a.cohort=='rotterdam','Rotterdam','TCGA')
a['prior_gap']=a.old_lo<a.old_hi
a['prior_open10']=(a.old_lo*10<=a.m)&(a.old_hi*10>a.m)
a['kind']=np.where(np.isinf(a.K),'impossible','finite')
r=a[a.task=='reverse']
assert (r.K>=r.old_lo).all() and (r.K<=r.old_hi).all()
a.loc[np.isinf(a.K),'fraction']=np.nan
a=a[['panel','cohort','pair','day','clock','focus','n','m','IPCW','task','margin','old_lo','old_hi','prior_gap','prior_open10','stage','kind','K','fraction','at10','witness_adverse']]
a.to_csv(out/'all.csv',index=False,float_format='%.12g')
rows=[]
for name,x in [('TCGA',a[a.panel=='TCGA']),('TCGA10',a[a.focus==1]),('Rotterdam',a[a.panel=='Rotterdam'])]:
 for (cl,p),y in x.groupby(['clock','margin']):
  j=y.set_index(['cohort','pair','day'])
  f=j[j.task=='lose_lead'];r=j[j.task=='reverse'];assert f.index.equals(r.index) and (f.K<=r.K).all()
  for b in [0,10,100]:
   first=int((100*f.K>b*f.m).sum())
   rev=int((100*r.K<=b*r.m).sum())
   rows.append(dict(scope=name,clock=cl,delta=p,budget_percent=b,n=len(f),strict_lead_all=first,opposite_margin_possible=rev,neither=len(f)-first-rev,
      prior_reverse_brackets=r.prior_gap.sum(),prior_reverse_open10=r.prior_open10.sum(),finite_K=r.K.notna().sum()-np.isinf(r.K).sum(),infinite_K=np.isinf(r.K).sum(),
      median_loss_K_over_m=np.median(f.K/f.m),median_reverse_K_over_m=np.median(r.K/r.m)))
s=pd.DataFrame(rows);s.to_csv(out/'counts.csv',index=False,float_format='%.12g')
f=a[(a.focus==1)&(a.clock=='conservative')].pivot(index=['cohort','pair','m','IPCW'],columns=['task','margin'],values='K')
f.columns=['loss0','loss01','loss02','rev0','rev01','rev02']
assert (f.rev02>f.rev0).all() and len(f)==10
f.to_csv(out/'ten.csv',float_format='%.12g')
print(s[(s.clock=='conservative')&(s.budget_percent>0)][['scope','delta','budget_percent','strict_lead_all','neither','opposite_margin_possible','prior_reverse_brackets','prior_reverse_open10']].to_string(index=False))
