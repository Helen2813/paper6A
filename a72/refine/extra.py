from certify import *
def test(problem,leaves,rec):
 base,gains,w=problem
 _,_,_,_,t,e,a,b,h,*_=rec
 u=np.flatnonzero(~e&(t<h))
 if not len(leaves):return np.array([],int)
 # Reduce equal unary and release-sign blocks.
 rr=t[u].astype(int)
 dd=np.unique(np.concatenate([t[e],t[e]+1,rr+1,rr+2,[h]])).astype(int);dd=dd[(dd>=1)&(dd<=h)]
 v=gains[:,dd]
 n=len(u)
 maxs=np.empty(len(leaves),int)
 for start in range(0,len(leaves),256):
  idx=np.array(leaves[start:start+256]);nv=len(idx)
  tmp=np.full(nv,10**8)
  W=w[idx[:,:,None],idx[:,None,:]]
  for a in [0,2,1]:
   # allocate each edge between favorable outgoing and incoming directions
   T=2*v[idx]+a*(np.maximum(W,0).sum(2)[:,:,None]*(dd<h)[None,None,:])+(2-a)*np.maximum(-W,0)@np.sign(dd-1-rr[idx[:,:,None]])
   tmp=np.minimum(tmp,T.max(2).sum(1)//2)
  maxs[start:start+nv]=base+tmp
 return maxs
if __name__=='__main__':
 for rec,z,k in iterprobs():
  R=elements(rec,z.sign_ref);v,hi,leaves=search(*R,k)
  res=test(R,leaves,rec)
  print(rec[:4],k,len(leaves),max(res,default=-1),sum(res>=0),flush=True)
