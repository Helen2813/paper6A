// Feasible placements for each hidden-count, plus a separate valid cardinality relaxation.
#include <vector>
#include <algorithm>
#include <cstdint>
#include <cassert>
using namespace std;
using ll=int64_t;
using vec=vector<int>;
static int sgn(double z){return (z>1e-8)-(z< -1e-8);}
extern "C" int path(int n,int Q,int dir,const int*t,const int*event,const double*A,const double*B,ll*val,int*assign,ll*cap){
 auto D=[&](int i,int j){return dir*(sgn(A[i]-A[j])-sgn(B[i]-B[j]));};
 vec F,U,L;for(int i=0;i<n;i++){
  if(event[i]&&t[i]<=Q)F.push_back(i);else if(!event[i]&&t[i]<Q)U.push_back(i);else L.push_back(i);
 }
 int m=U.size();ll base=0;
 for(int i:F)for(int j=0;j<n;j++)if(!event[j]||t[j]>t[i])base+=D(i,j);
 val[0]=cap[0]=base;
 if(!m)return 0;
 vector<vec> unary(m,vec(Q+1)),w(m,vec(m));
 vec start(m),best(m);
 for(int a=0;a<m;a++){
  int i=U[a],s=0;start[a]=t[i]+1;
  for(int j:L)s+=D(i,j);
  for(int b=0;b<m;b++){w[a][b]=D(i,U[b]);s+=w[a][b];}
  for(int j:F)unary[a][t[j]]+=D(i,j);
  for(int b=Q;b>t[i];b--){int c=unary[a][b];unary[a][b]+=s;s+=2*c;}
  best[a]=*max_element(unary[a].begin()+start[a],unary[a].end());
 }
 // Share a fraction beta of every unilateral gain among its k-1 selected neighbours.
 cap[1]=base+*max_element(best.begin(),best.end());
 vector<ll> z(m),v(m-1);
 for(int k=2;k<=m;k++){
  ll hi=INT64_MAX;
  for(ll b:{1,2,3,4}){
   for(int i=0;i<m;i++){
    int a=0;for(int j=0;j<m;j++)if(j!=i)v[a++]=b*best[j]+2*(k-1)*abs(w[i][j]);
    if(k<m)nth_element(v.begin(),v.begin()+k-1,v.end(),greater<ll>());
    ll a0=(4-b)*(k-1)*best[i];for(int j=0;j<k-1;j++)a0+=v[j];z[i]=a0;
   }
   if(k<m)nth_element(z.begin(),z.begin()+k,z.end(),greater<ll>());
   ll a=0;for(int j=0;j<k;j++)a+=z[j];
   ll d=4*(k-1);hi=min(hi,base+(a-(a<0?d-1:0))/d);
  }
  cap[k]=hi;
 }
 // Keep per-day conditional contributions; a zero date denotes a late failure.
 for(int pass=0;pass<2;pass++){
  vector<vec> g=unary;vec pos(m,0);ll current=base;
  auto update=[&](int i,int b,int s){
   for(int j=0;j<m;j++)if(w[j][i]){
    int u=s*w[j][i];
    for(int d=start[j];d<b;d++)g[j][d]+=u;
    for(int d=max(start[j],b+1);d<=Q;d++)g[j][d]-=u;
   }
  };
  auto add=[&](int i,int b){current+=g[i][b];update(i,b,1);pos[i]=b;};
  auto remove=[&](int i){int b=pos[i];current-=g[i][b];update(i,b,-1);pos[i]=0;};
  auto date=[&](int i){
   if(pass==0)return int(max_element(g[i].begin()+start[i],g[i].end())-g[i].begin());
   return int(Q-(max_element(g[i].rbegin(),g[i].rend()-start[i])-g[i].rbegin()));
  };
  auto next=[&](){
   int ix=-1,b=-1,c=-1000000000;
   for(int i=0;i<m;i++)if(!pos[i]){
    int d=date(i);
    if(g[i][d]>c){ix=i;b=d;c=g[i][d];}
   }
   add(ix,b);
  };
  auto worst=[&](){
   int ix=-1,c=1000000000;
   for(int i=0;i<m;i++)if(pos[i]&&g[i][pos[i]]<c){ix=i;c=g[i][pos[i]];}
   return ix;
  };
  auto move=[&](){
   for(int i=0;i<m;i++)if(pos[i]){
    int d=date(i);if(g[i][d]>g[i][pos[i]]){remove(i);add(i,d);}
   }
  };
  auto keep=[&](int k){
   if(current>val[k]){val[k]=current;copy(pos.begin(),pos.end(),assign+k*m);}
  };
  for(int k=1;k<=m;k++){
   next();move();
   if(k<m){remove(worst());next();}
   keep(k);
  }
  for(int k=m-1;k>=1;k--){remove(worst());move();keep(k);}
 }
 return m;
}
