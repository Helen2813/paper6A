import last, numpy as np,contextlib,io,json
args=last.lastdata()
with contextlib.redirect_stdout(io.StringIO()):one,=last.subs(*args)
store={}
def capture(g,r,p,allowed):
 store['allowed']=allowed.copy()
 return orig(g,r,p,allowed)
orig=last.dp;last.dp=capture
record=last.dual(*args,one)
t,e,a,b,h,s,p,k=args;h=int(h)
u=np.flatnonzero((~e)&(t<h))[one]
z=np.where(e,t,h+1)
fixed=np.setdiff1d(np.arange(len(t)),u)
# raw units. Pay the denominator for every strictly ordered pair, directly
def pay(i,j):
 def c(x):return 1 if abs(x)<=1e-8 else 2 if x>0 else 0
 return int(s*100*(c(a[i]-a[j])-c(b[i]-b[j]))-2*p)
base=sum(pay(i,j) for i in fixed for j in fixed if z[i]<=h and z[i]<z[j])
row=[[pay(i,j) for j in u] for i in u]
def bits(x):
 while x:
  v=x&-x;yield v.bit_length()-1;x-=v
allowed=store['allowed'];beg=np.argmax(allowed,axis=1)
assert np.all((beg+1)>t[u])
states={0:base};count=0
for day in reversed(np.flatnonzero(allowed.any(0))):
 eligible=sum(1<<int(i) for i in np.flatnonzero(allowed[:,day]))
 required=sum(1<<int(i) for i in np.flatnonzero(beg==day))
 amounts={i:sum(pay(u[i],j) if day+1<z[j] else pay(j,u[i]) if z[j]<day+1 else 0 for j in fixed) for i in bits(eligible)}
 nxt={}
 for later,prev in states.items():
  need=required&~later;can=eligible&~(later|need)
  vals={i:v+sum(row[i][j] for j in bits(later)) for i,v in amounts.items() if not ((later>>i)&1)}
  opt=can
  while True:
   chosen=need|opt
   w=prev+sum(vals[i] for i in bits(chosen))
   key=chosen|later
   if w>nxt.get(key,-10**15):nxt[key]=w
   count+=1
   if not opt:break
   opt=(opt-1)&can
 states=nxt
assert states=={(1<<k)-1:record['retained_max']}
print(json.dumps(dict(reverse_max=next(iter(states.values())),transitions=count,forward=record),indent=2))
