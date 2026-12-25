import os,csv,numpy as np,pandas as pd
from concurrent.futures import ProcessPoolExecutor
from prepare import verify,O,Q,digest,records,endpoints
from models import PAIRS
from cert import assess,eps
from weights import rows,DAYS
def one(data):
 k,h=data;p=Q/(k+'_sealed.npz');assert digest(p)==h
 a=np.load(p);ids=a['ids'];f=records(ids,None,'outcome')
 assert (f.type.str.lower()==k).all()
 ok,t,e=endpoints(f);org=a['org'][ok];sc={key:a[key][ok] for key in a.files if key not in ('ids','org')}
 e=e[ok];t=t[ok];n=len(t)
 assert n>1
 w=rows(k,t,e,sc,org)
 res=[];flow=[]
 for q in DAYS:
  z=t<=q
  flow.append(dict(type=k,day=q,n=n,orgs=len(set(org)),invalid_test=int(sum(~ok)),all_deaths=int(e.sum()),deaths_to_day=sum(e&z),cens_before=sum(~e&(t<q)),cens_at=sum(~e&(t==q)),cens_through=sum(~e&z),fraction_before=np.mean(~e&(t<q)),fraction_through=np.mean(~e&z),observed_beyond=sum(~z),tied_death_pairs=sum(a*(a-1)//2 for a in np.unique(t[e&z],return_counts=True)[1])))
  for pair,(a,b) in PAIRS.items():
   for clock in ('conservative','end'):
    v=assess(t,e,sc[a],sc[b],q,clock)
    res.append(dict(**w[pair,q],**v,n=n,control=int(pair in ['noise','permuted','self']),equal_ranking=int(np.all(abs((sc[a][:,None]-sc[a])-(sc[b][:,None]-sc[b]))<1e-12))))
 print(k,'evaluated',len(res),flush=True)
 return res,flow
def run():
 verify()
 seal=[(r['type'],r['sha256']) for r in csv.DictReader(open(O/'predictions.sha.csv'))]
 assert len(seal)==len(set(k for k,h in seal))==9
 with ProcessPoolExecutor(int(os.getenv('A71_WORKERS','4'))) as pool:
  out=list(pool.map(one,seal))
 r=pd.DataFrame([z for rs,f in out for z in rs]);f=pd.DataFrame([z for rs,fs in out for z in fs])
 assert len(r)==504 and len(f)==36
 assert not r.duplicated(['type','pair','clock','day']).any()
 r.to_csv(O/'comparisons.csv',index=False);f.to_csv(O/'cohorts.csv',index=False)
if __name__=='__main__':run()
