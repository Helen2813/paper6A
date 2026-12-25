from method import *
import pandas as pd
from tools76 import queue,checkfiles
D=Path(__file__).resolve().parents[1];P=Path(os.environ['A71_PRIVATE']);F=W/'chunks';F.mkdir(parents=True,exist_ok=True)
pairs={'add_RNA':('joint','clin'),'add_stage_grade':('clin','dem'),'clin_vs_RNA':('clin','rna'),'transfer':('mix','joint')}
days=[1095,365,730,1825]
def setup():
 checkfiles(D/'LOCK.sha')
 for i in (71,72,73,75,76):checkfiles(R/f'a{i}/MANIFEST.sha256')
 z=sha(D/'LOCK.sha')+sha(Path(__file__))+sha(D/'src/method.py')
 stamp=W/'code.sha'
 if stamp.exists():assert stamp.read_text()==z
 else:stamp.write_text(z)
 assert sha(P/'blinded.xlsx')==(R/'a72/audit/cdr.sha').read_text().strip()
 cdr=pd.read_excel(P/'blinded.xlsx',sheet_name='TCGA-CDR',usecols=['bcr_patient_barcode','OS','OS.time','type']).set_index('bcr_patient_barcode')
 old=pd.read_csv(R/'a71/outputs/cohorts.csv').set_index(['type','day'])
 panels={};meta=[]
 for k,H in pd.read_csv(R/'a71/outputs/predictions.sha.csv').values:
  f=P/f'{k}_sealed.npz';assert sha(f)==H
  d=np.load(f);v=cdr.loc[d['ids']];assert v.type.str.lower().eq(k).all()
  t=pd.to_numeric(v['OS.time'],errors='coerce').to_numpy(float)
  x=pd.to_numeric(v.OS,errors='coerce').to_numpy(float)
  valid=np.isfinite(t)&(t>=0)&(t==np.floor(t))&np.isin(x,[0,1])
  for q in days:
   ids=valid&((t>q)|(x==1))
   y=np.minimum(t[ids],q+1).astype(int);e=y<=q
   prev=old.loc[k,q]
   assert len(y)==prev.n-prev.cens_through and e.sum()==prev.deaths_to_day
   S={j:d[j][ids] for j in ['clin','dem','joint','rna','mix']}
   T=(y+1).astype(float)
   truth={a:complete(T,S[u],S[v],q+1)[0] for a,(u,v) in pairs.items()}
   for r in estimate(y,e,S,q,pairs):
    a=r['pair'];v0=truth[a];s=sign(v0)
    assert (not np.isfinite(v0) and not r['supported']) or (r['supported'] and abs(r['ip']-v0)<1e-12 and abs(r['lower']-v0)<1e-12 and abs(r['upper']-v0)<1e-12)
    if k=='sarc' and a=='add_stage_grade':assert s==0
    meta.append(dict(cohort=k,q=q,pair=a,n_full=prev.n,n=len(y),events=e.sum(),excluded=prev.cens_through,truth=v0,true_sign=s))
   panels[k,q]=(y,e,S,truth)
 pd.DataFrame(meta).to_csv(W/'base.csv',index=False)
 return panels
def task(k,q,idx):
 file=F/f'{k}_{q}_{idx:03d}.csv'
 if file.exists():return
 y,e,S,truth=panels[k,q];n=len(y)
 high=S['clin']>np.median(S['clin'])
 rows=[]
 for i in range(idx,idx+10):
  seed=int.from_bytes(hashlib.sha256(f'P6_A79_R01|{k}|{q}|{i}'.encode()).digest(),'big')
  r=np.random.default_rng(seed);d=r.integers(0,q+1,n);u=r.random(n);elig=d<y
  pr=np.log(u)-np.log1p(-u)
  for p in (20,60):
   h0=(u<p/100)&elig;m=int(h0.sum())
   for mech,cond in [('random',None),('outcome',e),('score',high)]:
    if cond is None:a=h0
    else:
     z=np.argsort(np.where(elig,pr-np.log(4.)*cond,np.inf),kind='stable')
     a=np.zeros(n,bool);a[z[:m]]=True
    assert a.sum()==m and np.all(d[a]<y[a])
    oy=np.where(a,d,y);oe=e&~a
    assert np.all(y[oe]==oy[oe]) and np.all(y[~oe]+1>oy[~oe])
    lost=int((a&e).sum())
    for w in estimate(oy,oe,S,q,pairs):
     v0=truth[w['pair']];s=sign(v0)
     assert w['m']==m
     if w['supported']:
      assert w['lower']-1e-12<=v0<=w['upper']+1e-12
      assert all(w[x] in (0,s) for x in ['separate','joint','inter'])
      if w['leader']*s==-1:assert w['lo']<=lost
      if k=='sarc' and w['pair']=='add_stage_grade':assert w['leader']==0 and abs(w['lower'])<1e-12 and abs(w['upper'])<1e-12
     rows.append(dict(cohort=k,q=q,draw=i,p=p,mechanism=mech,n=n,truth=v0,true_sign=s,lost=lost,**w))
 temp=file.with_suffix('.part')
 pd.DataFrame(rows).to_csv(temp,index=False);os.replace(temp,file)
if __name__=='__main__':
 panels=setup()
 print('A79 restored',len(panels),'complete-subset panels')
 queue('A79',task,[(k,q,i)for q in days for i in range(0,200,10) for k,r in panels if q==r])
 files=sorted(F.glob('*.csv'));assert len(files)==720
 x=pd.concat([pd.read_csv(f,float_precision='round_trip')for f in files],ignore_index=True)
 assert len(x)==172800 and not x.duplicated(['cohort','q','draw','p','mechanism','pair']).any()
 assert (x.groupby(['cohort','q','draw','p']).m.nunique()==1).all()
 x.to_csv(W/'all.csv',index=False)
 print('Done',len(x))
