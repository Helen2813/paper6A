from types import SimpleNamespace
from study import *
from tight import test82
def solveit(arg):
 v,row=arg
 co,pt,q,clock,t,e,a,b,h,ipcw,nom,cert,l,u=v
 p=round(row.margin*100)*(1 if row.task=='reverse' else -1)
 cut=int(row.task=='reverse')
 t,e,a,b=g.canonical(t,e,a,b)
 maxk=min(int(min(row.hi-1,row.m)),row.m)
 history=[];nodes=0;caps=0;low=row.lo
 for k in range(int(row.lo),maxk+1):
  for mode in range(6):
   upper,cnt,cap=test82(t,e,a,b,h,-sign(ipcw),p,k,mode,cut,30000)
   nodes+=cnt;caps+=cap
   if upper<cut:
    history.append(f'{k}/{mode}/{upper}');low=k+1;break
  else:break
 if low>row.m:low=np.inf
 assert low<=row.hi
 return dict(index=row.Index,lo_new=low,nodes=nodes,caps=caps,exclude=' '.join(history))
if __name__=='__main__':
 checkfiles(folder/'POST.sha')
 old=pd.read_csv(folder/'results/detail.csv')
 alljobs={a[:4]:a for a,_ in jobs()}
 data=[(alljobs[(r.cohort,r.pair,r.day,r.clock)],r) for r in old.itertuples() if r.lo<r.hi]
 data=[(a,SimpleNamespace(**r._asdict())) for a,r in data]
 with ProcessPoolExecutor(int(os.getenv('P6_WORKERS',6))) as pool:
  results=list(pool.map(solveit,data))
 tab=pd.DataFrame(results).set_index('index')
 tab.to_csv(out/'refined.csv')
 z=old.loc[tab.index,['cohort','day','pair','clock','margin','lo','hi']].join(tab)
 print(z.to_string(index=False))
