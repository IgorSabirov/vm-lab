#include "../fourth/ring.hpp"
#include <cstdio>
using namespace model;
int main(){
setup();Ring R(2);
puts("u,v,w,sign,m,k,period,L256,L512,L1024,L2048,L4096,events,lowA,lowB,nonzero");
for(int u=0;u<256;++u)for(int v=u;v<256;++v)for(int s=2;s<=3;s++){
std::vector<byte>x{(byte)u,(byte)v};R.set(x);int L=2,t=0,p=0,ev=0;
int len[14]={};
for(t=1;t<=4096;t++){
 int a=R.apply(L,s); ev+=a!=L;L=a;
 if((t&(t-1))==0)len[__builtin_ctz(t)]=L;
 if(L==2&&((R.data()[0]==u&&R.data()[1]==v)||(R.data()[0]==v&&R.data()[1]==u))){p=t;break;}
}
int A=0,B=0,NZ=0;
for(int j=0;j<L;j++){ A+=!!(R.data()[j]&80); B+=!!(R.data()[j]&160);NZ+=!!R.data()[j];}
printf("%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d\n",u,v,(u!=v)+1,(s==2)?1:-1,!!(u&5)+!!(v&5),!!(u&10)+!!(v&10),p,len[8],len[9],len[10],len[11],len[12],ev,A,B,NZ);
}}
