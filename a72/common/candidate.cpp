#include <functional>
#include <algorithm>
#include <vector>
#include <numeric>
#include <cstdint>
#include <cmath>
using namespace std;
using ll=long long;
using VI=vector<int>;
using VL=vector<ll>;
const ll BAD=-1000000000000LL;
static inline int sgn(double a){return (a>1e-8)-(a< -1e-8);}
struct Union{
 VI p;
 Union(int n):p(n,-1){}
 int root(int u){int r=u;while(p[r]>=0)r=p[r];while(u!=r){int a=p[u];p[u]=r;u=a;}return r;}
 void unite(int a,int b){a=root(a);b=root(b);if(a==b)return;
  if(p[a]>p[b])swap(a,b);
  p[a]+=p[b];p[b]=a;
 }
};
static VL mergeMax(const VL &x,const VL &y){
 VL u(x.size()+y.size()-1,BAD);
 for(int i=0;i<(int)x.size();i++)for(int j=0;j<(int)y.size();j++)u[i+j]=max(u[i+j],x[i]+y[j]);
 return u;
}
static VL comb(const VI &ids,const VL &x,const VL &y,const VL &deg){
 VL a,b;a.reserve(ids.size());b.reserve(ids.size());ll W=0;
 for(int i:ids){a.push_back(x[i]);b.push_back(y[i]);W+=deg[i];}
 sort(a.rbegin(),a.rend());sort(b.rbegin(),b.rend());
 VL f(ids.size()+1,0);ll l=0,r=W;
 for(int i=0;i<(int)a.size();i++){l+=a[i];r+=b[i];f[i+1]=min(l,r);}
 return f;
}
// Input is packed F then U then L. Days are positive for events, >=0 for early censors.
// In continuous mode an event at index j lies to the right of gap j.
extern "C" void outer(int n,int e,int m,int Q,int disc,const int *day,const double *A,const double *B,
                     int *component,ll *nums,double *out){
 auto D=[&](int i,int j){return sgn(A[i]-A[j])-sgn(B[i]-B[j]);};
 const int J=e+m;
 ll base=0,known=0,knownN=0,freeN=0,tf=0;
 VI g(Q+1);
 for(int f=0;f<e;f++){
  g[day[f]]++;
  for(int j=f+1;j<e;j++)if(day[f]!=day[j]){
   base+=D(f,j);knownN+=D(f,j);known++;
  }else tf++;
  for(int j=e;j<J;j++){
   int d=D(f,j);base+=d;
   if(day[f]<=day[j]){knownN+=d;known++;}else freeN+=abs(d);
  }
  for(int j=J;j<n;j++){int d=D(f,j);base+=d;knownN+=d;known++;}
 }
 Union sets(m);
 VL u[2]={VL(m),VL(m)},v[2]={VL(m),VL(m)},deg[2]={VL(m),VL(m)};
 VI pp(Q+1),pm(Q+1),a(Q+1);
 // Count still blocked hidden subjects, including zero-disagreement pairs.
 VI blocked(Q+1,0);
 VL rent[2]={VL(m+1),VL(m+1)};
 if(disc){
  for(int i=0;i<m;i++)blocked[day[e+i]]++;
  for(int h=Q;h>0;--h)blocked[h-1]+=blocked[h];
 }
 for(int i=0;i<m;i++){
  int id=e+i;
  fill(pp.begin(),pp.end(),0);fill(pm.begin(),pm.end(),0);fill(a.begin(),a.end(),0);
  for(int j=0;j<m;j++){
   int z=D(id,e+j);if(!z)continue;
   if(j>i){freeN+=abs(z);sets.unite(i,j);}
   if(z>0){deg[0][i]+=z;pm[day[e+j]]+=z;}
   else{deg[1][i]-=z;pp[day[e+j]]-=z;}
  }
  int late=0;
  for(int j=J;j<n;j++){int z=D(id,j);late+=z;freeN+=abs(z);}
  for(int j=0;j<e;j++)a[day[j]]+=D(id,j);
  ll up=BAD,up2=BAD,dn=BAD,dn2=BAD;
  int sp=0,sm=0;ll bestpos=BAD,bestneg=BAD;
  for(int h=Q;h>day[id];--h){
   sp+=pp[h];sm+=pm[h];
   ll hval=late+(disc?1:2)*a[h];
   up=max(up,hval-sp);up2=max(up2,hval-2*sp);
   dn=max(dn,-hval-sm);dn2=max(dn2,-hval-2*sm);
   if(disc){
    // D of all blocked j has sum sm-sp. A known tie removes its pair from d.
    ll shared=2LL*(g[h]-blocked[h]);
    bestpos=max(bestpos,shared+hval+sm-sp);
    bestneg=max(bestneg,shared-hval-sm+sp);
   }
   late+=2*a[h];
  }
  if(disc){rent[0][1+i]=bestpos;rent[1][1+i]=bestneg;}
  u[0][i]=up+deg[0][i];v[0][i]=up2;
  u[1][i]=dn+deg[1][i];v[1][i]=dn2;
 }
 vector<VI> parts(m);
 for(int i=0;i<m;i++){component[i]=sets.root(i);parts[component[i]].push_back(i);}
 VL best[2]={VL(1,0),VL(1,0)};
 int largest=0,count=0;
 for(auto &ids:parts)if(!ids.empty()){
  largest=max(largest,(int)ids.size());count++;
  for(int s=0;s<2;s++)best[s]=mergeMax(best[s],comb(ids,u[s],v[s],deg[s]));
 }
 if(disc)for(auto &r:rent){
  sort(r.begin()+1,r.end(),greater<ll>());
  partial_sum(r.begin()+1,r.end(),r.begin()+1);
 }
 int mx=*max_element(g.begin(),g.end());
 double values[4]={-2,-2,-2,-2};
 for(ll k=0;k<=m;k++){
  ll r=e+k,hi=r*(2*n-r-1)/2-tf;
  if(hi==0)continue;
  ll lo=disc?max({known,1LL,hi-k*(k-1)/2-k*mx}):hi;
  for(int s=0;s<2;s++){
   ll x=(s?-base:base)+best[s][k];
   ll y=(s?-knownN:knownN)+freeN;
   ll denom=2*(x>0?lo:hi);
   if(disc && x>0){
    const ll d0=(ll)e*(2*n-e-1)/2-tf;
    const ll shortfall=max(0LL,2*(d0+k*(n-J))-(s?-base:base)-rent[s][k]);
    denom=max(denom,x+shortfall);
   }
   values[s]=max(values[s],x/(double)denom);
   values[s+2]=max(values[s+2],y/(2.*(y>0?lo:hi)));
  }
 }
 for(int i=0;i<4;i++)out[i]=min(1.,values[i]);
 nums[0]=known;nums[1]=tf;nums[2]=base;nums[3]=largest;nums[4]=count;
}
// Maximize dir*N/d for two signs, N is doubled signed concordance numerator.
// One day may receive an entire subset. Never reuse a newly updated state on that day.
extern "C" int discrete(int n,int e,int m,int Q,const int *day,const double *A,const double *B,
                       ll base,ll den0,ll *result){
 const int J=e+m,K=1<<m,all=K-1;
 auto D=[&](int i,int j){return sgn(A[i]-A[j])-sgn(B[i]-B[j]);};
 vector<VI> unary(Q+1,VI(m));VI avail(Q+1),g(Q+1),cnt(K);
 for(int i=0;i<e;i++)g[day[i]]++;
 for(int i=0;i<m;i++){
  int id=e+i,v=0;
  for(int j=J;j<n;j++)v+=D(id,j);
  VI d(Q+1);
  for(int j=0;j<e;j++)d[day[j]]+=D(id,j);
  for(int b=Q;b>day[id];b--){
   avail[b]|=1<<i;unary[b][i]=v+d[b];v+=2*d[b];
  }
 }
 vector<VI> tail(m,VI(K));
 for(int s=1;s<K;s++){
  int i=__builtin_ctz((unsigned)s);int t=s&(s-1);cnt[s]=cnt[t]+1;
  for(int j=0;j<m;j++)tail[j][s]=tail[j][t]+D(e+j,e+i);
 }
 struct State{ll z,num,den;};
 for(int sg=0;sg<2;sg++){
  ll sign=sg?-1:1;
  ll P=sign*base,R=den0;
  if(!R){
   if(!m)return -1;
   P=sign*(unary[Q][0]+tail[0][all-1]);R=n-1;
  }
  int it=0;
  for(;;){
   if(++it>100)return -2;
   vector<State> a(K,State{INT64_MIN,0,0}),next;
   a[0]={R*sign*base-P*den0,sign*base,den0};
   VI score(K);
   for(int b=1;b<=Q;b++){
    if(!avail[b])continue;
    next=a;
    for(int S=avail[b];S;S=(S-1)&avail[b]){
     int remain=all^S;
     // For every nonempty group G placed simultaneously, contributions sum over the same remaining set.
     // Enumerate in increasing submask order so score[G without its lowest bit] is ready.
     for(int G=(-S)&S;G;G=(G-S)&S){
      int i=__builtin_ctz((unsigned)G);
      score[G]=score[G&(G-1)]+unary[b][i]+tail[i][remain];
      const State &pr=a[S^G];
      if(pr.z==INT64_MIN)continue;
      ll dp=(ll)cnt[G]*(n-J-g[b]+cnt[remain]);
      ll num=pr.num+sign*score[G],den=pr.den+dp;
      ll z=num*R-den*P;
      if(z>next[S].z)next[S]={z,num,den};
     }
    }
    a.swap(next);
   }
   State w=*max_element(a.begin(),a.end(),[](const State&x,const State&y){return x.z<y.z;});
   if(w.z<0)return -3;
   if(w.z==0)break;
   if(w.den<=0)return -4;
   P=w.num;R=w.den;
  }
  result[3*sg]=sign*P;result[3*sg+1]=2*R;result[3*sg+2]=it;
 }
 return 0;
}
// Validation after blind calculation, full times only. Excludes tied event pairs.
extern "C" void complete(int n,double tau,const double *t,const double *A,const double *B,ll *ret){
 ll z=0,p=0,tie=0;
 for(int i=0;i<n;i++)if(t[i]<=tau)for(int j=i+1;j<n;j++){
  if(t[i]==t[j]){tie++;continue;}
  z+=sgn(A[i]-A[j])-sgn(B[i]-B[j]);p++;
 }
 ret[0]=z;ret[1]=p;ret[2]=tie;
}
