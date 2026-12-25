// A82. Integer objective for adverse margin, bound + attained examples.
// Positive p asks if rival wins by >p/100. Negative p checks loss of lead > -p/100.
#include <vector>
#include <algorithm>
#include <numeric>
#include <cstdint>
#include <functional>
#include <cassert>
using namespace std;
using ll=int64_t;using V=vector<int>;using Mat=vector<V>;
static int sg(double x){return (x>1e-8)-(x< -1e-8);}
static ll floor2(ll x){return (x-(x<0))/2;}
static int relation(int a,int b,int w,int tie){return b==a?tie:b>a?w:-w;}
extern "C" int solve82(int n,int Q,int dir,int p,int limit,int lower,int higher,const int*t,const int*e,const double*A,const double*B,
 ll*att,ll*bound,int*dates,int*info){
  V F,U,L;
  for(int i=0;i<n;i++){
   if(e[i]&&t[i]<=Q) F.push_back(i);
   else if(!e[i]&&t[i]<Q) U.push_back(i);
   else L.push_back(i);
  }
  int m=U.size(),tie=2*p;auto w=[&](int i,int j){return 100*dir*(sg(A[i]-A[j])-sg(B[i]-B[j]));};
  ll base=0; V cnt(Q+1);
  for(int i:F){cnt[t[i]]++;for(int j=0;j<n;j++)if(!e[j]||t[j]>t[i])base+=w(i,j)-tie;}
  Mat g(m,V(Q+1)),W(m,V(m)),Z(m,V(m));V rel(m),best(m),ord(m);
  for(int i=0;i<m;i++){
   int u=U[i],z=0;rel[i]=t[u]+1;
   for(int j:L)z+=w(u,j);
   for(int j=0;j<m;j++){int v=w(u,U[j]);W[i][j]=v;z+=v;Z[i][j]=max(abs(v),tie);}
   for(int j:F)g[i][t[j]]+=w(u,j);
   for(int d=Q;d>=rel[i];--d){int y=g[i][d];g[i][d]=z+y+tie*cnt[d];z+=2*y;}
   best[i]=*max_element(g[i].begin()+rel[i],g[i].end());
  }
  auto start=[&](ll k){return base-tie*k*(ll(L.size())+m-k)-tie*k*(k-1)/2;};
  iota(ord.begin(),ord.end(),0);
  stable_sort(ord.begin(),ord.end(),[&](int i,int j){return best[i]>best[j];});
  att[0]=bound[0]=base;
  if(!m)return 0;
  // Prefix bound with maximum pair cost for remaining pairs. Additional bound
  // over subsets by charging each endpoint half (or all one way).
  ll b0=0;
  for(int k=1;k<=m;k++){b0+=best[ord[k-1]];bound[k]=start(k)+b0+ll(100)*k*(k-1);}
  for(int a=0;a<=2;a++){
   Mat all(m,V(m));
   for(int i=0;i<m;i++){
    V z;for(int j=0;j<m;j++)if(i!=j)z.push_back(Z[i][j]*(W[i][j]>0?a:W[i][j]<0?2-a:1));
    sort(z.begin(),z.end(),greater<int>());int cur=2*best[i];all[0][i]=cur;
    for(int k=1;k<m;k++){cur+=z[k-1];all[k][i]=cur;}
   }
   for(int k=1;k<=m;k++){
    auto &z=all[k-1];if(k<m)nth_element(z.begin(),z.begin()+k,z.end(),greater<int>());
    bound[k]=min(bound[k],start(k)+floor2(accumulate(z.begin(),z.begin()+k,ll(0))));
   }
  }
  // Explicit same-calendar construction, two deterministic day tie choices.
  int cut=p<=0?0:1;
  int first=m+1;
  if(base>=cut)first=0;
  for(int pass=0;pass<2;pass++){
   V when(m);Mat score=g;ll value=0;
   auto update=[&](int i,int d,int sign){
    for(int j=0;j<m;j++)if(j!=i){
     if(W[j][i]){
      int inc=sign*W[j][i];
      for(int b=rel[j];b<d;b++)score[j][b]+=inc;
      for(int b=max(rel[j],d+1);b<=Q;b++)score[j][b]-=inc;
     }
     if(d>=rel[j])score[j][d]+=sign*tie;
    }
   };
   auto add=[&](int i,int d){value+=score[i][d];when[i]=d;update(i,d,1);};
   auto drop=[&](int i){int b=when[i];value-=score[i][b];when[i]=0;update(i,b,-1);};
   auto pick=[&](int i){auto& row=score[i];
    if(pass)return int(Q-(max_element(row.rbegin(),row.rend()-rel[i])-row.rbegin()));
    return int(max_element(row.begin()+rel[i],row.end())-row.begin());};
   auto insert=[&](){int a=-1,d=-1,v=-1000000000;
    for(int i=0;i<m;i++)if(!when[i]){
     int b=pick(i);if(score[i][b]>v){a=i;v=score[i][b];d=b;}
    }add(a,d);};
   auto repair=[&](){
    for(int it=0;it<4;it++){
     bool change=false;
     for(int i=0;i<m;i++)if(when[i]){
      int b=pick(i);if(score[i][b]>score[i][when[i]]){drop(i);add(i,b);change=true;}
     }
     if(!change)break;
    }
   };
   auto remove_worst=[&](){int a=-1,v=1000000000;
    for(int i=0;i<m;i++)if(when[i]&&score[i][when[i]]<v){a=i;v=score[i][when[i]];}
    drop(a);};
   auto save=[&](int k){
    ll f=start(k)+value;
    if(f>att[k]){att[k]=f;copy(when.begin(),when.end(),dates+k*m);}
    assert(f<=bound[k]);if(f>=cut) first=min(k,first);
   };
   int top=m;
   for(int k=1;k<=m;k++){
    insert();repair();save(k);
    if(k<m){remove_worst();insert();repair();save(k);}
    // Negative limit requests all k for the exhaustive controls.
    if(limit>=0 && k>=min(first,higher)+2){top=k;break;}
   }
   for(int k=top-1;k>=1;k--){remove_worst();repair();save(k);}
  }
  // Tighten at exact k via include/exclude branch and bound, never infer from timeout.
  int end=min(first,higher);V chosen,gain=best;
  // Below Q each maximal conditional edge is nondecreasing in d.
  // A later noninferior unary day thus dominates an earlier one.
  // Check Q separately. Keeping a superset of essential days is harmless.
  Mat days(m);
  for(int i=0;i<m;i++){
   days[i].push_back(Q);int z=-1000000000;
   for(int d=Q-1;d>=rel[i];--d) if(g[i][d]>z){
    days[i].push_back(d); z=g[i][d];
   }
  }
  auto partial=[&](ll rough){
   ll tight=rough;
   for(int alpha=0;alpha<3;alpha++){
    ll total=0;
    for(int i:chosen){
     int own=-1000000000;
     // Maximum conditional edge to a selected neighbour is constant
     // between release dates, their successors, and Q.
     for(int d:days[i]){
      int v=2*g[i][d];
      for(int j:chosen)if(i!=j){
       int w0=W[i][j],mult=w0>0?alpha:w0<0?2-alpha:1;
       int vj=-1000000;
       if(d<Q)vj=w0;
       if(rel[j]<d)vj=max(vj,-w0);
       if(rel[j]<=d)vj=max(vj,tie);
       v+=mult*vj;
      }
      own=max(own,v);
     }
     total+=own;
    }
    tight=min(tight,floor2(total));
   }
   return tight;
  };
  for(int k=max(lower,1);k<end;k++)if(bound[k]>=cut){
   int vis=0;ll overall=INT64_MIN;
   function<bool(int,int,ll)> prune=[&](int from,int r,ll fixed){
    if(++vis>abs(limit))return false;
    ll constant=start(k)+fixed;
    auto close=[&](ll u){if(u>=cut)return false;overall=max(overall,u);return true;};
    if(!r)return close(constant) || close(start(k)+partial(fixed));
    V rest;rest.reserve(m-from);
    for(int j=from;j<m;j++)rest.push_back(gain[ord[j]]);
    if(m-from>r)nth_element(rest.begin(),rest.begin()+r,rest.end(),greater<int>());
    ll high=ll(100)*r*(r-1)+accumulate(rest.begin(),rest.begin()+r,ll(0));
    if(close(constant+high))return true;
    if(r>=2){
     V v;v.reserve(m-from);
     for(int a=from;a<m;a++){
      int i=ord[a],s=0;
      V h;h.reserve(m-from-1);
      for(int j=from;j<m;j++)if(j!=a)h.push_back(Z[i][ord[j]]);
      if(r<m-from)nth_element(h.begin(),h.begin()+r-1,h.end(),greater<int>());
      s=accumulate(h.begin(),h.begin()+r-1,0);v.push_back(2*gain[i]+s);
     }
     if(m-from>r)nth_element(v.begin(),v.begin()+r,v.end(),greater<int>());
     high=min(high,floor2(accumulate(v.begin(),v.begin()+r,ll(0))));
     if(close(constant+high))return true;
    }
    if(r<=2 && chosen.size()>1 && close(start(k)+partial(fixed)+high))return true;
    int i=ord[from];chosen.push_back(i);
    for(int j=from+1;j<m;j++)gain[ord[j]]+=Z[i][ord[j]];
    bool ok=prune(from+1,r-1,fixed+gain[i]);
    for(int j=from+1;j<m;j++)gain[ord[j]]-=Z[i][ord[j]];
    chosen.pop_back();
    if(!ok)return false;
    return r==m-from || prune(from+1,r,fixed);
   };
   bool ok=prune(0,k,0);info[0]+=vis;
   if(!ok){info[1]=vis>abs(limit);break;}
   bound[k]=min(bound[k],overall);assert(bound[k]>=att[k]);
  }
  return m;
}
