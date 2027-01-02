#define main archived_main
#include "second.cc"
#undef main
#include <cassert>
#include <initializer_list>
int main(){
 build();
 for(int n=2;n<=4;n++) for(int law=0;law<2;law++)for(int r:{1,16}){
  long long count=0,total2=0,table[3][3]={};
  for(int j=0;j<n;j++)for(int a:{1,4,5})for(int b:{2,8,10}){
   int g[32]={};g[0]=a;g[j]|=b;
   for(int code=0;code<(r==1?1:(1<<(4*n)));code++){
    int w[32]={};
    for(int k=0;k<n;k++)w[k]=(code>>(4*k))&15;
    int p=0,f=0;
    for(int s:{-1,1}){
     int u[32],v[32],h[32],k[32];
     int m=step(g,w,n,s,law,u,v);
     int m2=step(u,v,m,s,law,h,k);
     total2-=s*(m2-m);
     if(s>0)f=m-n;else p=m-n;
    }
    table[p+1][f+1]++;count++;
   }
  }
  printf("n=%d %c r=%d inputs=%lld J=%lld sum2=%lld\n",n,law?'G':'S',r,count,table[2][0]-table[0][2],total2);
  assert(table[2][0]-table[0][2]==(law?(r==1?1:1LL<<(4*(n-2))):0));
  if(n>=3)assert(total2==(law&&r==16?225LL<<(4*(n-3)):0));
 }
}
