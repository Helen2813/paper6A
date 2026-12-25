// Directional upper bounds for fixed count of hidden deaths. See LOCAL.md.
#include <vector>
#include <algorithm>
#include <array>
#include <numeric>
#include <cstdint>
using namespace std;
using ll=int64_t;
inline int sg(double x){ return (x>1e-8)-(x< -1e-8); }
extern "C" int local_bound(int n,int Q,int sigma,const int *t,const int *event,const double *A,const double *B,ll *out){
 auto D=[&](int i,int j){return sigma*(sg(A[i]-A[j])-sg(B[i]-B[j]));};
 vector<int> U,F,L;
 for(int i=0;i<n;++i){
   if(event[i] && t[i]<=Q)F.push_back(i);
   else if(!event[i] && t[i]<Q)U.push_back(i);
   else L.push_back(i);
 }
 int m=(int)U.size();
 int div=2;
 ll base=0;
 for(int i:F){
   for(int j:F)if(t[j]>t[i])base+=D(i,j);
   for(int j:U)base+=D(i,j);
   for(int j:L)base+=D(i,j);
 }
 // All attainable numerators are multiples of div.
 for(int i=0;i<n;++i)for(int j=0;j<i;++j)if(D(i,j)%2)div=1;
 out[0]=base;
 if(!m)return 0;
 // Only distinct breakpoints of unary terms, releases and last day are needed.
 vector<int> changes(Q+3,0),days;
 changes[Q]=1;
 for(int i:F){changes[t[i]]=1;changes[t[i]+1]=1;}
 for(int i:U){changes[t[i]+1]=1;changes[t[i]+2]=1;}
 for(int b=1;b<=Q;++b)if(changes[b])days.push_back(b);
 constexpr int DEN=4;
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
     array<int,4*DEN+1> hist{};
     for(int j=0;j<m;++j)if(i!=j){
       int v=row[i][j],c=t[U[j]],value=0;
       if(v>0)value=alpha*v*(b<Q);
       if(v<0)value=(DEN-alpha)*(-v)*((c<b-1)-(c>b-1));
       hist[value+2*DEN]++;
     }
     int val=DEN*g[i][b];best[1][i]=max(best[1][i],val);
     int k=1;
     for(int v=2*DEN;v>=-2*DEN;--v)for(int h=0;h<hist[v+2*DEN];h++){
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
}
