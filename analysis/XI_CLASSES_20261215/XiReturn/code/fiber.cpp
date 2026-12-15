#include <array>
#include <iostream>
#include <algorithm>
#include <vector>
#include <cassert>
using namespace std;
using Cell=array<int,4>; // G+, G-, E+, E-
using Field=vector<Cell>;
int main(){
 cout<<"n,sign,g0,e0,gw,ew,t0,tw,pred0,predw,exact,mask_size\n";
 for(int n=4;n<=128;n+=2)for(int sign:{1,-1}){
   int w=n/2;
   Field target(n);
   for(int i=0;i<n;i++) {
     if(i==0||i==w){int a=i? -sign:sign;target[i]={a,-a,-a,a};}
     else target[i].fill(i<w?-sign:sign);
   }
   array<int,4> dist{};int recovered=0;
   for(int k=0;k<16;k++){
     auto f=target;
     for(int j:{0,1,2,3}){
       auto &r=f[j<2?0:w]; int p=2*(j%2);
       r[p]=(k>>j&1)?-1:1;r[p+1]=-r[p];
     }
     auto raw=f;
     vector<int> stamp(n,-1);
     for(int t=0;t<2*n;t++){
       Field next(n);
       for(int i=0;i<n;i++){
          const auto& r=f[i];
          if(stamp[i]<0 && r[0]!=r[1] && r[0]==r[3] && r[1]==r[2]) stamp[i]=t;
          int a=stamp[i]>=0;
          next[i][2]=r[a];next[i][3]=r[1-a];
          next[(i+1)%n][0]=r[2];next[(i+n-1)%n][1]=r[3];
       }
       f.swap(next);
     }
     auto expected=[&](int i){
        if(raw[i][0]!=raw[i][2])return 0;
        if(raw[i][0]!=target[i][0])return 1;
        int j=w-i; return raw[j][2]==target[j][0]?n-1:2*n-1;
     };
     assert(stamp[0]==expected(0)&&stamp[w]==expected(w));
     int t=max(stamp[0],stamp[w]);dist[t==0?0:t==1?1:t==n-1?2:3]++;
     bool exact=f==target;
     assert(exact==(raw[0][2]==target[0][2]&&raw[w][2]==target[w][2]));
     recovered+=exact;
     cout<<n<<','<<sign<<','<<raw[0][0]<<','<<raw[0][2]<<','<<raw[w][0]<<','<<raw[w][2]<<','<<stamp[0]<<','<<stamp[w]<<','<<expected(0)<<','<<expected(w)<<','<<exact<<','<<count_if(stamp.begin(),stamp.end(),[](int x){return x>=0;})<<'\n';
   }
   assert((dist==array<int,4>{4,5,3,4})&&recovered==4);
 }
}
