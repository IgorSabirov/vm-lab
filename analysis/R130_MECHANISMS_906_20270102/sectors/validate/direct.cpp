#include "ring.hpp"
#include <cstdio>
#include <cstdlib>
using namespace model;
int main(int argc,char**argv){
  setup(); int n=std::atoi(argv[1]), r=std::atoi(argv[2]);
  assert(n>=2&&((r==16&&n<=3)||(r==1&&n<=6)));
  Ring ring(n); std::vector<byte> x(n);
  long long sums[7][7][4][3]={};
  long long tot=1;for(int i=0;i<n;++i)tot*=16*r;
  for(long long z=0;z<tot;++z){
    auto p=z; int m=0,k=0;
    for(int i=0;i<n;++i){x[i]=p%(16*r); p/=16*r;m+=!!(x[i]&5);k+=!!(x[i]&10);}
    for(int ray=0;ray<4;++ray){
      ring.set(x);int len=n;
      for(int t=0;t<3;++t){
        int next=ring.apply(len,ray);
        sums[m][k][ray][t]+=next-len;
        len=next;
      }
    }
  }
  for(int m=0;m<=n;m++)for(int k=0;k<=n;k++){
     printf("%d,%d,%d,%d",r,n,m,k);
     for(int t=0;t<3;t++){
       for(int ray=0;ray<4;ray++)printf(",%lld",sums[m][k][ray][t]);
     }
     puts("");
  }
}
