// Independent A73 oracle. Count each pair when its first member exits.
// No A72 row decomposition, upper bound, heuristic path or extrema code.
#include <vector>
#include <algorithm>
#include <cstdint>
using namespace std;
extern "C" int ledger(int n,int H,const int* day,const int* event,const double* a,const double* b,int* out){
 vector<int> u;
 for(int i=0;i<n;i++)if(!event[i]&&day[i]<H)u.push_back(i);
 int m=u.size();
 if(m>14||n>100)return -1;
 int M=1<<m;
 auto credit=[](double x,double y){if(x-y>1e-8)return 2;if(y-x>1e-8)return 0;return 1;};
 auto w=[&](int i,int j){return credit(a[i],a[j])-credit(b[i],b[j]);};
 const int BAD=-1000000;
 vector<int> hi(M,BAD),lo(M,-BAD);
 hi[0]=lo[0]=0;
 for(int h=1;h<=H;h++){
  int ready=0;
  vector<int> exit,late;
  for(int i=0;i<m;i++)if(day[u[i]]<h)ready|=1<<i;
  for(int i=0;i<n;i++){
    if(!event[i]&&day[i]<H)continue;
    if(event[i]&&day[i]==h)exit.push_back(i);
    if(!event[i]||day[i]>h)late.push_back(i);
  }
  vector<int> top(M,BAD),bottom(M,-BAD),row(m),subtotal(M);
  for(int S=ready;;S=(S-1)&ready){
    // S = full set of hidden exits through h. All others are still at risk.
    vector<int> later=late;
    for(int j=0;j<m;j++)if(!(S>>j&1))later.push_back(u[j]);
    int fixed=0;
    for(int i:exit)for(int j:later)fixed+=w(i,j);
    for(int s=S;s;s&=s-1){
     int i=__builtin_ctz((unsigned)s);row[i]=0;
     for(int j:later)row[i]+=w(u[i],j);
    }
    subtotal[0]=fixed;
    for(int G=0;;G=(G-S)&S){
      if(G)subtotal[G]=subtotal[G&(G-1)]+row[__builtin_ctz((unsigned)G)];
      int prior=S^G;
      if(hi[prior]!=BAD){
       top[S]=max(top[S],hi[prior]+subtotal[G]);
       bottom[S]=min(bottom[S],lo[prior]+subtotal[G]);
      }
      if(G==S)break;
    }
    if(!S)break;
  }
  swap(top,hi);swap(bottom,lo);
 }
 for(int i=0;i<2*(m+1);i++)out[i]=BAD;
 for(int s=0;s<M;s++){
   int k=__builtin_popcount((unsigned)s);
   out[k]=max(out[k],hi[s]);out[m+1+k]=max(out[m+1+k],-lo[s]);
 }
 return m;
}
