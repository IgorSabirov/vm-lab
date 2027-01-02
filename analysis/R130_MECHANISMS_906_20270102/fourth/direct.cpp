#include "ring.hpp"
#include <iostream>
using namespace model;
int main(){
 setup(); Ring q(3);
 for(int n:{2,3}){
  uint64_t tot=1ULL<<(8*n);
  long long sum[4][4]={};
  std::vector<byte>x(n);
  for(uint64_t u=0;u<tot;u++){
   for(int i=0;i<n;i++)x[i]=u>>(8*i);
   for(int law=0;law<4;law++){
     q.set(x);int len=n;
     for(int t=0;t<4;t++){
       int z=q.apply(len,law);sum[law][t]+=z-len;len=z;
     }
   }
  }
  for(int law=0;law<4;law++){
   std::cout<<n<<' '<<law;
   for(int t=0;t<4;t++)std::cout<<' '<<sum[law][t];
   std::cout<<std::endl;
  }
 }
}
