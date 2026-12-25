"""Audit three models on one calendar. Integer counts and verified witnesses."""
from method import *
from solver import lib,upper,comp
from tools76 import checkfiles
import pandas as pd,math
from concurrent.futures import ProcessPoolExecutor
D=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(W/'weighted'))
from mixture80 import upper80

def earliest(mask):
 ind=np.flatnonzero(mask)
 return int(ind[0]) if len(ind) else np.inf

def bounds(t,e,a,b,h):
 p=Problem(t,e,a,b,h,True)
 out=p.fast()[0];assert p.known
 return out

def panel(job):
 cohort,q,y,e,S,names,clock=job
 n=len(y);h=q+1
 t=(y+(e if clock=='same' else 1)).astype(float)
 order=np.lexsort((S[2],S[1],S[0],e,t))
 y,t,e,S=y[order],t[order],e[order],np.ascontiguousarray(S[:,order],float)
 u=(~e)&(t<h);m=int(u.sum())
 ok=int(g.supported(t,e,h) and m<=1500)
 meta=dict(cohort=cohort,q=q,clock=clock,n=n,events=int(sum(e&(t<=h))),m=m,supported=ok)
 if not ok:return meta,[],[]
 ip=cstats(y,e,S,q)
 for name,v in zip(names,ip):meta['C_'+name]=v
 single=[bounds(t,e,a,np.zeros(n),h) for a in S]
 single=[(max(-.5,a),min(.5,b)) for a,b in single]
 pairs=[(1,0),(2,0),(2,1)]
 U={};logs={};cals=[]
 late=np.where(e,t,np.maximum(h+1,t+1))
 cals.append((late,0,None))
 for i,j in pairs:
  a,b=S[i],S[j]
  J=bounds(t,e,a,b,h)
  L,H=single[i][0]-single[j][1],single[i][1]-single[j][0]
  lo,hi=max(L,J[0]),min(H,J[1]);assert lo<=hi+1e-12
  logs[i,j]=dict(**meta,contrast=names[i]+'-'+names[j],ipcw=ip[i]-ip[j],sep_lo=L,sep_hi=H,joint_lo=J[0],joint_hi=J[1],lo=lo,hi=hi)
  for _,z in comp(t,e,a,b,h):cals.append((z,int((z[u]<=h).sum()),None))
  for sig in (1,-1):
   vals=np.full(m+1,-10**12,np.int64);dates=np.zeros((m+1,m),np.int32);cap=np.empty_like(vals)
   nm=lib.path(n,h,sig,np.minimum(t,h+1).astype('i'),e.astype('i'),a,b,vals,dates.ravel(),cap)
   assert nm==m
   up=np.minimum(upper(t,e,a,b,h,sig),cap)
   if (sig==1 and hi< -1.e-12) or (sig==-1 and lo>1.e-12):up=np.minimum(up,-1)
   p,r=(i,j) if sig==1 else (j,i)
   U[p,r]=up
   assert np.all(vals<=up) and np.array_equal(vals[:2],up[:2])
   for k in range(m+1):
    z=late.copy();z[u]=np.where(dates[k]==0,h+1,dates[k])
    cals.append((z,k,(p,r,vals[k])))
 # Denominator bounds for the count-specific margin test.
 kk=np.arange(m+1,dtype=np.int64)
 cnt=np.unique(t[e&(t<=h)],return_counts=True)[1]
 v=int(cnt.sum());ties=int((cnt*(cnt-1)//2).sum())
 dx=n*(n-1)//2-(n-v-kk)*(n-v-kk-1)//2-ties
 dm=np.maximum(1,dx-kk*int(cnt.max())-kk*(kk-1)//2)
 # Equivalent to A78M, using the observed largest tied death group.
 vm=min(v,(1+math.isqrt(1+8*ties))//2)
 dm0=np.maximum(1,dx-kk*vm-kk*(kk-1)//2)
 assert np.all(dm>=dm0)
 B={};G={}
 for i in range(3):
  j,l=[a for a in range(3) if a!=i]
  G[i]=np.minimum(U[i,j],U[i,l])
  B[i]=[upper80(t,e,S[i],S[j],S[l],h,r) for r in (1,2,3)]
 vals=np.empty((len(cals),3),np.int64);ks=[];ds=[]
 for di,(z,k,expected) in enumerate(cals):
  assert np.all(z[~e]>t[~e]) and np.array_equal(z[e],t[e]) and int((z[u]<=h).sum())==k
  c,d,_=complete(z,S[1],S[0],h);cc,d2,_=complete(z,S[2],S[0],h)
  assert d2==d and dm[k]<=d<=dx[k]
  vals[di]=[0,round(c*2*d),round(cc*2*d)]
  if expected:
   p,r,a=expected;assert vals[di,p]-vals[di,r]==a
  ks.append(k);ds.append(d)
 ks=np.array(ks);ds=np.array(ds);check=set()
 for (i,j),up in U.items():assert np.all(vals[:,i]-vals[:,j]<=up[ks])
 def first_hit(mask):
  if not np.any(mask):return np.inf
  ids=np.flatnonzero(mask);di=ids[np.argmin(ks[ids])]
  check.add(di)
  return int(ks[di])
 def ahead(x,b):return 'possible' if x['witness_k']<=b else ('excluded' if x['mixture_k']>b else 'open')
 models=[]
 for i in range(3):
  j,l=[a for a in range(3) if a!=i]
  for r,bb in enumerate(B[i],1):
   assert np.all(4*vals[:,i]-r*vals[:,j]-(4-r)*vals[:,l]<=bb[ks])
  a=max(earliest(U[i,j]>=0),earliest(U[i,l]>=0))
  b=earliest(G[i]>=0);c=earliest(np.minimum.reduce([4*G[i]]+B[i])>=0)
  d=first_hit(vals[:,i]==vals.max(axis=1))
  assert a<=b<=c<=d
  item=dict(**meta,model=names[i],separate_k=a,same_k=b,mixture_k=c,witness_k=d)
  for label,budget in [('10pct',m//10),('full',m)]:
   item[label]=ahead(item,budget)
  models.append(item)
 for (i,j),row in logs.items():
  val=vals[:,i]-vals[:,j];rat=val/(2*ds)
  row.update(min_seen=rat.min(),max_seen=rat.max(),base=rat[0],both=int(rat.min()<0<rat.max()),calendars=len(cals))
  assert rat.min()>=row['lo']-1e-12 and rat.max()<=row['hi']+1e-12
  check.update([np.argmin(rat),np.argmax(rat)])
  ref=sign(row['ipcw'])
  if ref and np.isfinite(row['ipcw']):
   p,r=(j,i) if ref==1 else (i,j)
   for margin in (0,1,2):
    low=earliest(100*U[p,r]>2*margin*dm0)
    high=first_hit(100*(-ref*val)>2*margin*ds)
    assert low<=high
    row[f'K{margin}_lo']=low;row[f'K{margin}_hi']=high
 for di in check:
  for i in (1,2):
   vv,dd=g.direct(cals[di][0],S[i],S[0],h)
   assert dd==ds[di] and round(2*dd*vv)==vals[di,i]
 meta.update(calendars=len(cals),direct_checks=2*len(check))
 return meta,list(logs.values()),models
def tcga():
 P=Path(os.environ['A71_PRIVATE']);f=P/'blinded.xlsx'
 assert sha(f)==(R/'a72/audit/cdr.sha').read_text().strip()
 cdr=pd.read_excel(f,sheet_name='TCGA-CDR',usecols=['bcr_patient_barcode','OS','OS.time','type']).set_index('bcr_patient_barcode')
 for k,H in pd.read_csv(R/'a71/outputs/predictions.sha.csv').values:
  f=P/f'{k}_sealed.npz';assert sha(f)==H
  d=np.load(f);v=cdr.loc[d['ids']];assert v.type.str.lower().eq(k).all()
  t=pd.to_numeric(v['OS.time'],errors='coerce').to_numpy(float)
  x=pd.to_numeric(v.OS,errors='coerce').to_numpy(float)
  valid=np.isfinite(t)&(t>=0)&(t==np.floor(t))&np.isin(x,[0,1])
  names=['clin','rna','joint']
  for q in (365,730,1095,1825):
   yield k,q,t[valid].astype(int),x[valid].astype(bool),np.array([d[j][valid] for j in names]),names,'same'
def rotterdam():
 f=W/'rotterdam.csv'
 assert sha(f)==(D/'a81/DATA.sha').read_text().split()[0]
 p=np.load(W/'scores81.npz')
 assert hashlib.sha256(p['S'].tobytes()).hexdigest()==(D/'a81/scores.sha').read_text().split()[0]
 x=pd.read_csv(f,usecols=['pid','dtime','death']).loc[~p['tr']]
 assert np.array_equal(x.pid,p['ids']) and x.death.isin([0,1]).all() and (x.dtime>=0).all() and np.max(abs(x.dtime-x.dtime.round()))<1e-5
 for turn in ['same','later']:
  for q in [1825,365,730,1095]:
   yield 'rotterdam',q,x.dtime.round().to_numpy(int),x.death.to_numpy(bool),p['S'],list('DPR'),turn
if __name__=='__main__':
 checkfiles(D/'LOCK80_81.sha')
 for i in (71,72,73,75,76):checkfiles(R/f'a{i}/MANIFEST.sha256')
 for p,reader in ([('p81',rotterdam)] if os.environ.get('ONLY_ROT') else [('p80',tcga)]):
  out=W/p;out.mkdir(exist_ok=True)
  jobs=list(reader())
  with ProcessPoolExecutor(int(os.getenv('P6_WORKERS',6))) as pool:
   results=list(pool.map(panel,jobs))
  for j,name in enumerate(['panels','pairs','models']):
   rows=[row for s in results for row in ([s[j]] if j==0 else s[j])]
   pd.DataFrame(rows).to_csv(out/(name+'.csv'),index=False)
   print(p,name,len(rows),flush=True)
