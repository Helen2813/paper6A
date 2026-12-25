"""A82. Previously frozen TCGA and Rotterdam predictions. No refitting."""
from multi import *
import cross,itertools
from run import tasks
from independent import direct
from concurrent.futures import ProcessPoolExecutor,as_completed
folder=Path(__file__).resolve().parents[1]
out=cross.W82
def jobs():
 checkfiles(folder/'LOCK.sha')
 mat=pd.read_csv(folder/'input/old.csv')
 old={(z.cohort,z.pair,z.day,z.clock,round(100*z.delta)):z for z in mat.itertuples()}
 for v in itertools.islice(tasks(),272):
  co,pt,q,clock,t,e,a,b,h,ipcw,nom,cert,l,u=v
  s=sign(ipcw)
  if not s:
   assert co=='sarc' and cert=='tie'
   continue
  prior=[]
  for p in (0,1,2):
   z=old.pop((co,pt,q,clock,p))
   assert z.sign==s and z.m==sum(~e&(t<h)) and abs(z.ipcw-ipcw)<1e-12
   prior.append((z.lower,z.upper))
  yield v,prior
 assert not old
 tab=pd.read_csv(D/'a81/results/pairs.csv')
 for co,q,y,e,S,names,cl in rotterdam():
  t=(y+(e if cl=='same' else 1)).astype(float)
  for i,j in ((1,0),(2,0),(2,1)):
   key=names[i]+'-'+names[j]
   z=tab[(tab.q==q)&(tab.clock==cl)&(tab.contrast==key)].iloc[0]
   assert z.m==sum(~e&(t<q+1)) and sign(z.ipcw)
   yield (co,key,q,'conservative' if cl=='same' else 'end',t,e,S[i],S[j],q+1,z.ipcw,0,None,z.joint_lo,z.joint_hi),[(z['K%d_lo'%p],z['K%d_hi'%p]) for p in (0,1,2)]
def job(args):
 v,prior=args
 co,pt,q,clock,t,e,a,b,h,ipcw,nom,cert,l,u=v
 assert g.supported(t,e,h)
 low,high=Problem(t,e,a,b,h,True).fast()[0]
 assert abs(l-low)<1e-12 and abs(u-high)<1e-12
 s=sign(ipcw);m=int(sum(~e&(t<h)));t,e,a,b=g.canonical(t,e,a,b)
 def clip(k):return np.inf if k>m else k
 def num(v):return min(int(min(v,m+1)),m+1)
 res=[]
 def calc(p,orig,flip):
  prior_lo,prior_hi=orig
  start=num(prior_lo) if flip else 0
  end=num(prior_hi)
  # Known bounds from previous work excluded only for the corresponding strict version.
  if not p:start=0
  vals,ub,w,info=cross.run(t,e,a,b,h,-s,p,start,end,cap=25000)
  hits=lambda x:x>=int(flip)
  di=cross.first(vals,hits);step=cross.first(ub,hits)
  if di<=m:
   z=w(di);gap,npairs=direct(z,a,b,h);signed=-s*int(round(2*npairs*gap))
   assert npairs>0 and signed*100-2*p*npairs==vals[di] and hits(vals[di])
   actual=-s*gap
  else:actual=np.nan
  assert step<=di
  floor,ceil=max(start,step),min(end,di)
  if flip:floor=max(num(prior_lo),floor)
  if not flip:
   direct_low=l if s>0 else -u
   if direct_low> -p/100+1e-12:floor=m+1
  assert floor<=ceil,(co,pt,q,clock,p,orig,step,di)
  return dict(cohort=co,pair=pt,day=q,clock=clock,focus=int(q==1825 and nom!=0),n=len(t),m=m,IPCW=ipcw,task='reverse' if flip else 'lose_lead',margin=abs(p)/100,
   old_lo=prior_lo if flip else np.nan,old_hi=prior_hi if flip else np.nan,ub_first=clip(step),witness_k=clip(di),witness_adverse=actual,
   lo=clip(floor),hi=clip(ceil),status='impossible' if floor>m else 'exact' if floor==ceil else 'open' if ceil>m else 'bracket',
   at10='yes' if 10*ceil<=m else 'no' if 10*floor>m else 'open',nodes=info[0],cap=info[1])
 for p in [0,1,2]:
  res.append(calc(p,prior[p],True))
  res.append(calc(-p,(0,np.inf),False))
 return res
if __name__=='__main__':
 alljobs=list(jobs());assert len(alljobs)==288
 rows=[]
 with ProcessPoolExecutor(int(os.getenv('P6_WORKERS',6))) as pool:
  todo=[pool.submit(job,a) for a in alljobs]
  for i,f in enumerate(as_completed(todo)):
   rows.extend(f.result())
   if i%45==0:print('panels',i+1,flush=True)
 z=pd.DataFrame(rows).sort_values(['cohort','day','clock','pair','task','margin'])
 z.to_csv(out/'detail.csv',index=False)
 print(z.groupby([z.cohort=='rotterdam','clock','task','margin','status']).size().unstack(fill_value=0))
 print(z[(z.lo<z.hi)&(z.task=='reverse')][['cohort','day','pair','margin','clock','lo','hi','nodes','cap']].to_string(index=False))
