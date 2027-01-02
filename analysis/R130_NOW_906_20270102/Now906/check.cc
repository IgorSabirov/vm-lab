#define main archived_main
#include "second.cc"
#undef main
#include <cassert>
#include <numeric>
#include <algorithm>
long long mat[40][40];
void observe(int* g,int* w,int n,int law, long long weight=1){
  int u[32],v[32];
  int p=step(g,w,n,-1,law,u,v)-n;
  int f=step(g,w,n,1,law,u,v)-n;
  mat[16+p][16+f]+=weight;
}
void report(int n,int law, const char* type, long long expected){
  long long cube=0,total=0;
  bool sym=true;
  for (int i=0;i<40;i++) {
    long long margin=0;
    for(int j=0;j<40;j++) {
      long long w=mat[i][j];int x=i-j;
      total+=w;cube+=w*x*x*x;
      margin+=w-mat[j][i];
      if(w!=mat[j][i])sym=false;
      if(w)printf("cell %s %c %d %d %d %lld\n",type,law?'G':'S',n,i-16,j-16,w);
    }
    assert(!margin);
  }
  assert(total==expected);
  if(!law)assert(sym&&cube==0);
  long long gcd=std::gcd(cube,n*total);
  printf("test %s %c n=%d count=%lld symmetric=%d C3=%lld/%lld\n",type,law?'G':'S',n,total,sym,cube/gcd,n*total/gcd);
  if(law && type[0]=='p' && n>=4){
    int witness[3][3]={{0,2,0},{1,9*n-7,2},{1,1,0}};
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)assert(mat[15+i][15+j]==witness[i][j]);
  }
  for(auto &row:mat)for(auto &cell:row)cell=0;
}
int main(){
  build();
  for(int law=0;law<2;law++){
    for(int n=2;n<=15;n++){
      for(int a:{1,4,5})for(int b:{2,8,10})for(int i=0;i<n;i++){
        int g[16]={},w[16]={};g[0]=a;g[i]|=b;
        observe(g,w,n,law);
      }
      report(n,law,"pair",9*n);
    }
    for(int n:{2,3}){
      for(int x=0;x<(1<<(8*n));x++){
        int g[16]={},w[16]={};
        for(int i=0;i<n;i++){g[i]=(x>>(8*i))&15;w[i]=(x>>(8*i+4))&15;}
        observe(g,w,n,law);
      }
      report(n,law,"iid",1LL<<(8*n));
    }
  }
}
