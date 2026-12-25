// All scores in integer units. Each step adds one early censored event in
// interval b; staying in a state until a later bin costs nothing.
#include <vector>
#include <algorithm>
#include <cstdint>
using namespace std;
extern "C" void solve(int m,int e,const int *r,const int *a,const int *w,int *low,int *high){
 const int inf=100000000;
 vector<int> lo(1u<<m,inf),hi(1u<<m,-inf);
 vector<unsigned> p(m),q(m),p2(m),q2(m);
 for(int i=0;i<m;i++)for(int j=0;j<m;j++){
   int z=w[i*m+j];
   if(z>0)p[i]|=1u<<j;
   if(z<0)q[i]|=1u<<j;
   if(z>1)p2[i]|=1u<<j;
   if(z< -1)q2[i]|=1u<<j;
 }
 lo[0]=hi[0]=0;
 int ready=0;
 for(int b=0;b<=e;b++){
   while(ready<m && r[ready]<=b) ready++;
   // With no new releases and unchanged unary rewards this step is redundant
   if(b>0 && (ready==0 || r[ready-1]<b) && equal(a+b*m,a+b*m+ready,a+(b-1)*m))continue;
   for(unsigned s=1;s<(1u<<ready);s++){
     int l=lo[s],h=hi[s];
     for(unsigned v=s;v;v&=v-1){
       int i=__builtin_ctz(v);unsigned prev=s^(1u<<i);
       int u=a[b*m+i]+__builtin_popcount(p[i]&~s)-__builtin_popcount(q[i]&~s)
           +__builtin_popcount(p2[i]&~s)-__builtin_popcount(q2[i]&~s);
       l=min(l,lo[prev]+u);h=max(h,hi[prev]+u);
     }
     lo[s]=l;hi[s]=h;
   }
 }
 for(int i=0;i<=m;i++){low[i]=inf;high[i]=-inf;}
 for(unsigned s=0;s<lo.size();s++){
   int k=__builtin_popcount(s);
   low[k]=min(low[k],lo[s]);high[k]=max(high[k],hi[s]);
 }
}
