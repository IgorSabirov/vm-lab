// Full rectangular inputs without neutral cells. Search for a genuinely varying pair
// of mediator bits even on the four natural runs. Finite cone inside a 32x32 torus.
#include <bitset>
#include <array>
#include <string>
#include <iostream>
#include <cassert>
#include <algorithm>
using namespace std;
using F=bitset<1024>;
struct State{ F p,x; };
using Four=array<State,4>;
constexpr int T=6,K=5,O=13;
long long C[3][T+1][4]={};
int pos(int x,int y){return (x+O)+32*(y+O);}
inline F op(const F& X, int m){
 F a=X<<1,b=X>>1,c=X<<32,d=X>>32;
 F lo=a^b^c^d,hi=(a&b)^(c&d)^((a^b)&(c^d)),h=a|b;
 return (m==2? (lo^hi):(lo&~hi))&~((h<<32)|(h>>32));
}
inline F advance1(State& s,int m){
 F f=op(s.x,m);
 F b=s.p^f;s.p=s.x;s.x=b;return f;
}
void test(const Four& states,int i,int t,int m,string grid,int weight){
 array<Four,4> w;
 for(int a=0;a<4;a++)for(int b=0;b<4;b++){
  w[a][b]=states[a];w[a][b].p[i]=b&1;w[a][b].x[i]=b>>1;
 }
 for(int d=1;d<=K;d++){
  F good,contrast;good.set();good.reset(i);
  for(int a=0;a<4;a++){
   F g0=advance1(w[a][0],m), g1=advance1(w[a][1],m),g2=advance1(w[a][2],m),g3=advance1(w[a][3],m);
   good&=(g0^g3)&~((g0^g1)|(g0^g2));
   if(a==0)contrast=g3;else good&=~(contrast^g3);
  }
  C[m][t][3]+=weight*good.count();
  if(good.any())for(int j=0;j<1024;j++)if(good[j]){
   cout<<m<<","<<grid<<","<<weight<<","<<t<<","<<d<<","<<i%32-O<<","<<i/32-O<<","<<j%32-O<<","<<j/32-O<<",";
   for(auto&z:states)cout<<(z.p[i]+2*z.x[i]);
   cout<<","<<contrast[j]<<"\n";
  }
 }
}
void sweep(int W,int H,int bound,int m){
 int n=W*H;
 for(int u=0;u<n;u++)for(int v=u+1;v<n;v++){
  auto id=[&](int i,int f){int x=i%W,y=i/W;if(f&1)x=W-1-x;if(f&2)y=H-1-y;if(f&4)swap(x,y);return y*W+x;};
  int sym=(W==H?8:4),rep=0;bool leader=true;
  for(int j=0;j<sym;j++){int a=id(u,j),b=id(v,j);if(a>b)swap(a,b);
   if(a*n+b<u*n+v)leader=false;
   rep+=(a==u&&b==v);}
  if(!leader)continue;
  int weight=sym/rep;
  int a=pos(u%W,u/W),b=pos(v%W,v/W);
  string grid(n,'0');grid[u]='u';grid[v]='v';State init;
  auto make=[&](auto&& make,int i,int rem)->void{
   if(i!=n){
    if(i==u||i==v){make(make,i+1,rem);return;}
    int k=pos(i%W,i/W);
    grid[i]='0';make(make,i+1,rem);
    if(rem){
     grid[i]='1';init.p.set(k);make(make,i+1,rem-1);init.p.reset(k);
     grid[i]='2';init.x.set(k);make(make,i+1,rem-1);init.x.reset(k);
    }
    grid[i]='0';return;
   }
   Four z={init,init,init,init};
   for(int j=0;j<4;j++){(j&2?z[j].x:z[j].p).set(a);(j&1?z[j].x:z[j].p).set(b);}
   for(int t=1;t<=T;t++){
    C[m][t][0]+=weight;
    F A[4],B[4],D[4];
    for(int j=0;j<4;j++){advance1(z[j],m);A[j]=z[j].p&z[j].x;B[j]=z[j].p&~z[j].x;D[j]=z[j].x&~z[j].p;}
    F mixed= (A[0]^A[1])&~((A[0]^A[3])|(A[1]^A[2]));
    if(mixed.none())continue;
    C[m][t][1]+=mixed.count()*weight;
    F decisive=mixed&(B[0]|B[1]|B[2]|B[3])&(D[0]|D[1]|D[2]|D[3]);
    if(decisive.none())continue;
    C[m][t][2]+=decisive.count()*weight;
    for(int j=0;j<1024;j++)if(decisive[j])test(z,j,t,m,grid,weight);
   }
  };
  make(make,0,bound-2);
 }
}
#ifndef WIDE_LIBRARY
int main(int argc,char**argv){
 assert(argc==5);
 int w=stoi(argv[1]),h=stoi(argv[2]),k=stoi(argv[3]),m=stoi(argv[4]);assert(w<=4&&h<=4&&k>=2&&1<=m&&m<=2);
 cout<<"mode,grid,orbit,t,delay,mx,my,rx,ry,states,on3\n";
 sweep(w,h,k,m);
 cerr<<"width,height,bound,mode,time,contexts,eligible,both_naturally,strict\n";
 for(int t=1;t<=T;++t){cerr<<w<<","<<h<<","<<k<<","<<m<<","<<t;for(auto a:C[m][t])cerr<<","<<a;cerr<<"\n";}
}
#endif
