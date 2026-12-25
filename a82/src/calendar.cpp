#include <vector>
#include <cstdint>
#include <unordered_map>
#include <algorithm>
using namespace std;
using ll=int64_t;
using Mask=uint64_t;
// DP within the final fixed subset. Each day, choose any allowed subset of
// people who have not yet failed, including those at their last feasible day.
extern "C" ll sweep82(int n,int days,int tie,const ll* g,const ll* raw,const int* allow,ll* stats){
 using V=unordered_map<Mask,ll>;
 const ll empty=-(ll(1)<<60);
 Mask full=(Mask(1)<<n)-1;
 vector<Mask> may(days),must(days);
 for(int i=0;i<n;i++){
  int last=-1;
  for(int d=0;d<days;d++)if(allow[i*days+d]){may[d]|=(Mask(1)<<i);last=d;}
  if(last<0)return empty;
  must[last]|=Mask(1)<<i;
 }
 V prev,next;prev[0]=0;
 for(int d=0;d<days;++d)if(may[d]){
  next.clear();
  for(auto cur:prev){
   Mask active=full^cur.first;
   Mask need=must[d]&active;
   Mask can=(may[d]&active)^need;
   ll total=cur.second;
   ll gains[64];
   for(Mask z=can|need;z;z&=z-1){
    int i=__builtin_ctzll(z);
    ll v=g[i*days+d];
    for(Mask y=active;y;y&=y-1)v+=raw[i*n+__builtin_ctzll(y)];
    gains[i]=v;
    if(need&(Mask(1)<<i))total+=v;
   }
   for(Mask s=can;;s=(s-1)&can){
    int k=__builtin_popcountll(s|need);
    ll v=total+ll(tie)*k*(k-1)/2;
    for(Mask z=s;z;z&=z-1)v+=gains[__builtin_ctzll(z)];
    Mask key=cur.first|need|s;
    auto p=next.emplace(key,v);
    if(!p.second && p.first->second<v)p.first->second=v;
    ++stats[0];
    if(stats[0]>100000000 || next.size()>1000000)return empty+1;
    if(!s)break;
   }
  }
  prev.swap(next);
  stats[1]=max(stats[1],ll(prev.size()));
 }
 return prev.at(full);
}
