from solver import *
import os,hashlib,pandas as pd
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0,str(P/'actg'))
from trial import features,fitted,read,rng,samp
PAIRS={'add_RNA':('joint','clin'),'add_stage_grade':('clin','dem'),'clin_vs_RNA':('clin','rna'),'transfer':('mix','joint')}
def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def tasks():
 # Only previously evaluated test records. Mask and scores must agree with A71.
 path=Path(os.getenv('A71_PRIVATE',P.parent/'a71private'))
 assert digest(path/'blinded.xlsx')==(P/'audit/cdr.sha').read_text().strip()
 df=pd.read_excel(path/'blinded.xlsx',sheet_name='TCGA-CDR',usecols=['bcr_patient_barcode','OS','OS.time','type']).set_index('bcr_patient_barcode')
 tab=pd.read_csv(P/'audit/comparisons.csv',float_precision='round_trip')
 for k,h in pd.read_csv(P/'audit/predictions.sha.csv').values:
  f=path/(k+'_sealed.npz');assert h==digest(f);D=np.load(f)
  v=df.loc[D['ids']];assert v.type.str.lower().eq(k).all()
  t=pd.to_numeric(v['OS.time'],errors='coerce').to_numpy(float);e=pd.to_numeric(v.OS,errors='coerce').to_numpy(float)
  ok=np.isfinite(t)&(t>=0)&(np.floor(t)==t)&np.isin(e,[0,1])
  for row in tab[(tab.type==k)&(tab.control==0)&(tab.cert!='unsupported')].itertuples():
   assert row.n==sum(ok)
   a,b=[D[key][ok] for key in PAIRS[row.pair]]
   event=e[ok]==1;y=t[ok]+1-(~event)*(row.clock=='conservative')
   yield (k,row.pair,row.day,row.clock,y,event,a,b,row.day+1,row.uno,row.nominal_dir,row.cert,row.A70_lo,row.A70_hi)
 trial=read();T=trial.days.to_numpy(float);E=trial.cens.to_numpy(bool)
 pairs=pd.read_csv(P/'out/actg_pairs.csv',float_precision='round_trip')
 scores=pd.read_csv(P/'out/actg_scores.csv',float_precision='round_trip')
 facts=pd.read_csv(P/'out/actg_split.csv')
 for j in range(10):
  tr,te=samp(T,E,1068,rng(j,'outer'));fit,_=fitted(features(trial.iloc[tr]),T[tr],E[tr],j)
  raw=fit(features(trial.iloc[te]));perturb=fit(features(trial.iloc[te],rng(j,'features')))
  assert facts.loc[j,'score_hash']==hashlib.sha256(np.vstack(raw+perturb).tobytes()).hexdigest()
  e=E[te];y=T[te]+1-(~e);s=scores.query('split==@j and clock=="native"').set_index('model')
  for r in pairs.query('split==@j and clock=="native"').itertuples():
   yield ('ACTG'+str(j),f'M{r.A}_M{r.B}',730,'native',y,e,raw[r.A-1],raw[r.B-1],730,s.loc[r.A,'ipcw']-s.loc[r.B,'ipcw'],0,r.cert,r.joint_l,r.joint_u)
def one(item):
 k,pair,q,clock,y,e,a,b,h,ipcw,nom,cert,l,u=item
 observed=Problem(y,e,a,b,h,True).fast()[0];assert np.allclose(observed,[l,u],atol=1.e-12,rtol=0)
 rows=[];curves=[]
 if not np.isfinite(ipcw):raise ValueError('no point estimate')
 ref=int(ipcw>1e-12)-int(ipcw< -1.e-12)
 base=dict(cohort=k,pair=pair,day=q,clock=clock,cert=cert,ipcw=ipcw,nominal=int(nom!=0),ipcw_sign=ref)
 for sig in [-1,1]:
  z,hi,best=solve(y,e,a,b,h,sig)
  assert ref==0 or not nom or ref==nom
  rows.append(dict(**base,**z))
  if cert=='both':assert np.isfinite(z['flip_hi'])
  if (l>1e-12 and sig<0) or (u< -1e-12 and sig>0):assert z['loss_status']=='impossible'
  for i in range(len(hi)):
   curves.append([k,pair,q,clock,-sig,i,hi[i],best[i]])
 return rows,curves
def main():
 for row in (P/'LOCK_BUDGET').read_text().splitlines():
  h,f=row.split('  ');assert h==digest(P/f)
 jobs=list(tasks());print('Tasks:',len(jobs),flush=True);assert len(jobs)==302
 rows=[];curves=[]
 with ProcessPoolExecutor(int(os.getenv('P6_WORKERS','5'))) as pool:
  for i,(d,c) in enumerate(pool.map(one,jobs)):
   rows.extend(d);curves.extend(c)
   if i%50==49:print('done',i+1,flush=True)
 df=pd.DataFrame(rows)
 df.to_csv(P/'out/signs.csv',index=False)
 use=df[df.ipcw_sign==df.sign_ref];use.to_csv(P/'out/relative_to_ipcw.csv',index=False)
 a=use[(use.clock=='conservative')&(use.nominal==1)&(use.day==1825)]
 assert len(a)==10
 a.to_csv(P/'out/five_year.csv',index=False)
 print('All 10 5-year comparisons accounted for')
 pd.DataFrame(curves,columns='cohort pair day clock sign_ref k upper_directed_N achieved_directed_N'.split()).to_csv(P/'out/curves.csv',index=False)
if __name__=='__main__':main()
