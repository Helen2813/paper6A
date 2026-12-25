// Adapted from P6 A72 budget/local.cpp. See MIXTURE.md.
// Bound on 8 D [C_A - r/4 C_B - (4-r)/4 C_C] at each exact count.
// Scores are never averaged. Only sign differences are combined.
#include <cmath>
#include <functional>
#include <limits>
#include <vector>
#include <algorithm>
#include <array>
#include <numeric>
#include <cstdint>
using namespace std;
using ll=int64_t;
inline int sg(double x){ return (x>1e-8)-(x< -1e-8); }
extern "C" int mix_bound80(int n,int Q,int r,const int *t,const int *event,const double *A,const double *B,const double *C,ll *out) try {
 constexpr int DEN=4,MAXWT=8,HIST=MAXWT*DEN;
 static_assert(sizeof(int)==4,"requires int32");
 static_assert(std::numeric_limits<ll>::digits>=63,"requires int64");
 if(n<2 || n>10000 || Q<1 || Q>10000 || r<0 || r>4) return -1;
 auto D=[&](int i,int j){return 4*sg(A[i]-A[j])-r*sg(B[i]-B[j])-(4-r)*sg(C[i]-C[j]);};
 vector<int> U,F,L;
 for(int i=0;i<n;++i){
   if(event[i]<0 || event[i]>1 || t[i]<event[i] || t[i]>Q+1 ||
      !isfinite(A[i]) || !isfinite(B[i]) || !isfinite(C[i])) return -2;
   if(event[i] && t[i]<=Q)F.push_back(i);
   else if(!event[i] && t[i]<Q)U.push_back(i);
   else L.push_back(i);
 }
 int m=(int)U.size();
 if(m>1500) return -3;
 int div=0;
 ll base=0;
 for(int i:F){
   for(int j:F)if(t[j]>t[i])base+=D(i,j);
   for(int j:U)base+=D(i,j);
   for(int j:L)base+=D(i,j);
 }
 // All attainable numerators are multiples of div.
 for(int i=0;i<n && div!=1;++i)
   for(int j=0;j<i && div!=1;++j) div=std::gcd(div,D(i,j));
 if(div==0){std::fill(out,out+m+1,(ll)0);return m;}
 out[0]=base;
 if(!m)return 0;
 // Only distinct breakpoints of unary terms, releases and last day are needed.
 vector<int> changes(Q+3,0),days;
 changes[Q]=1;
 for(int i:F){changes[t[i]]=1;changes[t[i]+1]=1;}
 for(int i:U){changes[t[i]+1]=1;changes[t[i]+2]=1;}
 for(int b=1;b<=Q;++b)if(changes[b])days.push_back(b);
 vector<vector<int>> row(m,vector<int>(m)),g(m,vector<int>(Q+2));
 for(int i=0;i<m;i++){
   int z=0;for(int j:L)z+=D(U[i],j);
   for(int j=0;j<m;++j){row[i][j]=D(U[i],U[j]);z+=row[i][j];}
   for(int j:F)g[i][t[j]]+=D(U[i],j);
   for(int b=Q;b>=1;--b){int w=g[i][b];g[i][b]+=z;z+=2*w;}
 }
 for(int k=1;k<=m;++k)out[k]=INT64_MAX;
 for(int alpha=0;alpha<=DEN;alpha++){
   vector<vector<int>> best(m+1,vector<int>(m,-1000000000));
   for (int i=0;i<m;++i){
    for (int b:days){
     if(b<=t[U[i]])continue;
     array<int,2*HIST+1> hist{};
     for(int j=0;j<m;++j)if(i!=j){
       int v=row[i][j],c=t[U[j]],value=0;
       if(v>0)value=alpha*v*(b<Q);
       if(v<0)value=(DEN-alpha)*(-v)*((c<b-1)-(c>b-1));
       if(value < -HIST || value>HIST) return -4;
       hist[value+HIST]++;
     }
     int val=DEN*g[i][b];best[1][i]=max(best[1][i],val);
     int k=1;
     for(int v=HIST;v>=-HIST;--v)for(int h=0;h<hist[v+HIST];h++){
       k++;val+=v;best[k][i]=max(best[k][i],val);
     }
    }
   }
   for (int k=1;k<=m;++k){
     vector<int>& a=best[k];
     if(k<m)nth_element(a.begin(),a.begin()+k,a.end(),greater<int>());
     ll z=base*DEN+accumulate(a.begin(),a.begin()+k,(ll)0);
     // floor(z/(div*DEN)), including negatives.
     ll z0=(z-(z<0 ? div*DEN-1 : 0))/(div*DEN);
     out[k]=min(out[k],div*z0);
   }
 }
 return m;
} catch (...) {return -5;}
