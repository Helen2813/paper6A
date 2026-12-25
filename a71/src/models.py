import pandas as pd,numpy as np,re
from scipy.optimize import minimize
from scipy.special import logsumexp
from layout import seed
age='age_at_initial_pathologic_diagnosis'
fields=[age,'gender','ajcc_pathologic_tumor_stage','clinical_stage','histological_grade']
def group(v,grade=False):
 s=re.sub('[^A-Z0-9]','',str(v).upper())
 s=re.sub('^(GRADE|G)' if grade else '^(STAGE)','',s)
 for key,value in [('IV',4),('III',3),('II',2),('I',1),('4',4),('3',3),('2',2),('1',1),('0',0)]:
  if s.startswith(key) and re.fullmatch('[ABCD]?[0-9]?',s[len(key):]):return value
 return -1
def clinical(df):
 st=[group(x) if group(x)>=0 else group(y) for x,y in zip(df[fields[2]],df[fields[3]])]
 gr=[group(x,True) for x in df[fields[4]]]
 a=pd.to_numeric(df[age],errors='coerce').to_numpy(float)
 a[(a<0)|(a>120)]=np.nan
 gender=df.gender.astype(str).str.upper().map({'MALE':1.,'FEMALE':0.}).to_numpy()
 z=np.column_stack([a,gender,np.isnan(a),np.isnan(gender),[v<0 for v in st],np.maximum(st,0),[v<0 for v in gr],np.maximum(gr,0)]).astype(float)
 return z
def standard(x,j):
 a=x[j];med=np.array([np.nanmedian(v) if np.isfinite(v).any() else 0 for v in a.T]) if np.isnan(x).any() else 0.
 x=np.where(np.isnan(x),med,x)
 m=x[j].mean(axis=0);s=x[j].std(axis=0)
 return np.clip((x-m)/np.where(s>1e-8,s,1),-5.,5.)*(s>1e-8)
def riskblock(x,t,e):
 # Breslow risk sets include withdrawals recorded on the day of a death.
 o=np.argsort(-t,kind='stable');t=t[o];e=e[o];x=x[o]
 starts=np.r_[0,np.flatnonzero(np.diff(t))+1]
 ends=np.r_[starts[1:]-1,len(t)-1];events=np.add.reduceat(e.astype(float),starts)
 return x,e,ends,events
def loval(beta,blocks):
 loss=0.;grad=np.zeros(len(beta));ne=0
 for x,e,ends,events in blocks:
  a=x@beta;mx=a.max();z=np.exp(a-mx);s=z.cumsum()[ends]
  assert s.min()>0
  loss+=events@(np.log(s)+mx)-a[e].sum()
  u=np.zeros(len(a));u[ends]=events/s
  grad+=x.T@(z*np.cumsum(u[::-1])[::-1]-e)
  ne+=e.sum()
 return loss/ne+.05*(beta@beta),grad/ne+.1*beta
def fit(arrays):
 blocks=[riskblock(*v) for v in arrays if v[2].sum()]
 if not blocks:raise ValueError('no train events')
 p=blocks[0][0].shape[1]
 r=minimize(loval,np.zeros(p),args=(blocks,),method='L-BFGS-B',jac=True,options={'gtol':1e-8,'ftol':1e-12,'maxiter':1500,'maxls':60})
 if not np.isfinite(r.x).all() or np.max(np.abs(r.jac))>1e-4:raise ValueError(('cox',r.message,np.max(abs(r.jac))))
 return r.x
def build(x,y,c,t,e,tr,k):
 # t,e are training-only arrays indexed by the same row keys. Test values are masked.
 j=tr&(y==k)
 if not e[j].any():return None
 v=np.var(x[j],axis=0)
 col=np.argsort(-v,kind='stable')[:128]
 C=standard(c,j);Z=standard(x[:,col],j)
 allx=np.column_stack((C,Z))
 scores={}
 for name,F in [('dem',C[:,:4]),('clin',C),('rna',Z),('joint',allx)]:
  scores[name]=F@fit([(F[j],t[j],e[j])])
 source=[]
 for h in np.unique(y):
  if h==k:continue
  a=tr&(y==h);xh=x[a][:,col]
  zh=standard(xh,np.ones(len(xh),bool))
  source.append((zh,t[a],e[a]))
 u=Z@fit(source)
 def scale(b):
  s=b[j].std()
  return (b-b[j].mean())/s if s>1e-8 else b*0
 scores['mix']=.75*scale(scores['joint'])+.25*scale(u)
 return scores,col
PAIRS={'add_RNA':('joint','clin'),'add_stage_grade':('clin','dem'),'clin_vs_RNA':('clin','rna'),'transfer':('mix','joint'),'permuted':('clin','perm'),'noise':('jitter','clin'),'self':('clin','clin')}
def controls(sc,k):
 s=sc['clin'];sc['perm']=np.random.default_rng(seed(k,'permute')).permutation(s)
 sc['jitter']=s+np.random.default_rng(seed(k,'noise')).normal(size=len(s))*max(np.std(s),1e-6)*.01
 return sc
