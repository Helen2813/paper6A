"""Verify blind lock, create training-only models, seal forecasts before reading any test outcomes into the evaluation."""
import os,json,hashlib
from pathlib import Path
import numpy as np,pandas as pd,openpyxl
from layout import L,P,seed,digest,split
from models import age,fields,clinical,build,controls
O=P/'outputs'
Q=Path(os.environ['A71_PRIVATE']).resolve() if 'A71_PRIVATE' in os.environ else P.parent/'a71private'
def verify():
 if not __debug__:raise ValueError('Python assertions required')
 for f in ['FREEZE.sha','LOCK71']:
  for ln in (P/f).read_text().splitlines():
   h,fn=ln.split('  ')
   assert digest(P/fn)==h,(fn,'lock')
 assert digest(Q/'blinded.xlsx')==(L/'cdr.sha').read_text().strip()
def records(ids,y,mode):
 wb=openpyxl.load_workbook(Q/'blinded.xlsx',read_only=True,data_only=True)
 w=wb['TCGA-CDR'];at={a:i for i,a in enumerate(next(w.values))};v={}
 selected=set(ids)
 for row in w.iter_rows(min_row=2,values_only=True):
  code=row[at['bcr_patient_barcode']]
  if code not in selected:continue
  assert code not in v
  keys=['type',*fields] if mode=='baseline' else ['type','OS','OS.time']
  v[code]=[row[at[a]] for a in keys]
 wb.close()
 return pd.DataFrame.from_dict(v,orient='index',columns=keys).reindex(ids).reset_index(drop=True)
def endpoints(df):
 t=pd.to_numeric(df['OS.time'],errors='coerce').to_numpy(float)
 e=pd.to_numeric(df['OS'],errors='coerce').to_numpy(float)
 valid=np.isfinite(t)&(t>=0)&(t==np.floor(t))&np.isin(e,[0,1])
 return valid,np.where(valid,t,0).astype(int),e==1
def prep():
 verify();x,y,g,ids,org,te=split()
 assert hashlib.sha256(ids.tobytes()+te.tobytes()+g.tobytes()).hexdigest()==(L/'split.sha').read_text().strip()
 b=records(ids,y,'baseline')
 matched=(b.type.str.lower().to_numpy()==y)
 c=clinical(b);tr=matched&~te
 # Held-out dates/status not mapped here. Model functions never see test outcomes.
 tv,tt,ee=endpoints(records(ids[tr],y[tr],'outcome'))
 t=np.zeros(len(x),int);e=np.zeros(len(x),bool)
 t[tr]=tt;e[tr]=ee;tr[tr]=tv
 assert not (tr&te).any() and not set(org[tr]).intersection(org[te])
 frows=[];seal=[]
 for k in np.unique(y):
  a=tr&(y==k);j=te&matched&(y==k);n=int(sum(j))
  if not any(a&e):raise ValueError('no events in training cohort '+k)
  pred,genes=build(x,y,c,t,e,tr,k)
  # Negative test of fit leakage. Perturb all held-out features and labels together.
  rng=np.random.default_rng(seed(k,'mutate'))
  xm=x.copy();xm[te]=rng.normal(size=xm[te].shape);cm=c.copy();cm[te]=123.
  pred2,gg=build(xm,y,cm,np.where(te,777,t),np.where(te,~e,e),tr,k)
  assert (genes==gg).all() and all(np.array_equal(pred[m][tr],pred2[m][tr]) for m in pred)
  del xm
  sc=controls({m:s[j] for m,s in pred.items()},k)
  assert all(np.isfinite(z).all() for z in sc.values())
  p=Q/(k+'_sealed.npz')
  np.savez(p,ids=ids[j],org=org[j],**sc)
  seal.append([k,digest(p)])
  frows.append(dict(type=k,pre_QC_included=sum(y==k),type_unmatched=sum((y==k)&~matched),invalid_train=sum((y==k)&~te&matched&~tr),train=sum(a),train_events=sum(a&e),n_scored=n,train_org=len(set(org[a])),scored_org=len(set(org[j])),stage_coded_train=sum(c[a,4]==0),grade_coded_train=sum(c[a,6]==0),stage_coded_scored=sum(c[j,4]==0),grade_coded_scored=sum(c[j,6]==0),mutation_pass=1,genes_hash=hashlib.sha256(g[genes].tobytes()).hexdigest()))
  print(k,'predictions sealed, mutation passed',flush=True)
 pd.DataFrame(seal,columns=['type','sha256']).to_csv(O/'predictions.sha.csv',index=False)
 pd.DataFrame(frows).to_csv(O/'training.csv',index=False)
if __name__=='__main__':prep()
