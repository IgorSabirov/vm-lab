#include <bits/stdc++.h>
using namespace std;
using U=unsigned char;
int L[2][256];
int f[2][256][256];
const int W=192;
struct R{
 int n;
 U x[W];
 inline void Q(){
  U q=x[0];
  for(int i=0;i<n-1;i++)x[i]=L[0][(x[i]&170)|(x[i+1]&85)];
  x[n-1]=L[0][(x[n-1]&170)|(q&85)];
 }
 inline void mQ(){
  U q=x[n-1];
  for(int i=n-1;i>0;i--)x[i]=(L[1][x[i]]&170)|(L[1][x[i-1]]&85);
  x[0]=(L[1][x[0]]&170)|(L[1][q]&85);
 }
 inline bool I(){
  U y[W];
  int t=0;
  for(int i=0;i<n;i++){
   int a=x[i],b=x[i+1==n?0:i+1];
   int g=f[0][a][b];if(g<0)return false;
   if(!g)y[t++]=a;
   else if(g==1)y[t++]=17,y[t++]=34;
   else if(g==2)y[t++]=136,y[t++]=68;
   else if(g==3||g==4){
     if(i==n-1){if(!t)return false;--t;memmove(y,y+1,t);}
     y[t++]=g==3?51:204;
     ++i;
   }
  }
  n=t;memcpy(x,y,t);return true;
 }
};
void setup(){
 for(int i=0;i<256;i++)for(int h=0;h<2;h++){
  int q=0;
  for(int a:{i%16,i/16}){
   int b=(a>>2)|((a&3)<<2);
   if((a&5)&&(a&10))b^=a&(h?3:12);
   q=(q>>4)|(b<<4);
  }
  L[h][i]=q;
  for(int j=0;j<256;j++){
   auto g=[](int x,int y){return x==3?1:x==12?2:x==1&&y==2?3:x==8&&y==4?4:0;};
   int a=g(i%16,j%16),b=g(i/16,j/16);
   f[h][i][j]=a==b?a:-1;
  }
 }
}
string show(const R &x,int a){string w;for(int i=0;i<x.n;i++)w+="0123456789ABCDEF"[(x.x[i]>>(4*a))&15];return w;}
void test(R& c,int depth){
 R a,b;a.n=b.n=c.n;memcpy(a.x,c.x,c.n);memcpy(b.x,c.x,c.n);
 int Am=0,Bm=0;
 for(int i=1;i<=depth;i++){
  if(!a.I())return;
  a.Q();
  b.mQ();if(!b.I())return;
  Am=max(Am,a.n);Bm=max(Bm,b.n);
  if(i==32&&max(Am,Bm)<=c.n)return; // candidate
  if(i==128&&min(Am,Bm)<=c.n+2)return;
  if(min(Am,Bm)>c.n+80||max(Am,Bm)>W/2)break;
 }
 if(min(Am,Bm)>c.n+26){
  #pragma omp critical
  cout<<show(c,0)<<' '<<show(c,1)<<' '<<Am<<' '<<Bm<<endl;
 }
}
int main(int argc,char**argv){
 setup();
 int n=atoi(argv[1]);int q=atoi(argv[2]);
 int count=0;const int A[4]={0,1,4,5},B[3]={2,8,10};
 vector<vector<int>>pos;
 for(int m=1;m<(1<<n);++m)if(__builtin_popcount(m)==q){
   vector<int> a;for(int j=0;j<n;j++)if(m&(1<<j))a.push_back(j);
   pos.push_back(a);
 }
 #pragma omp parallel for schedule(dynamic,32)
 for(int z=0;z<(1ULL<<(2*(n-1)));z++){
  R base;base.n=n;
  int x=z;
  for(int j=1;j<n;j++,x/=4)base.x[j]=17*A[x%4];
  for(auto p:pos){
   int mask=pow(3,q);
   for(int y=0;y<mask;++y){
    R a;memcpy(a.x,base.x,n);a.n=n;a.x[0]=0;
    int dy=y;
    for(auto j:p)a.x[j]+=17*B[dy%3],dy/=3;
    U init=a.x[0];
    for(int w:{0x14,0x15,0x45}){
     a.x[0]=w+init;
     test(a,1280);
    }
   }
  }
 }
}
