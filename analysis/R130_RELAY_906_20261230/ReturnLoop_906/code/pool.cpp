#include "word.hpp"
#include <omp.h>
using U=unsigned long long;
L law[2];
struct Trial{int last,changes,n,n0,valid;};
pair<int,int> meter(const W&w){
 int d[2][4]={};
 for(int i:w)d[0][A(i)]++,d[1][B(i)]++;
 // The binary entropy of x and ternary entropy of the whole colour for a fixed carrier count.
 // Up to 6, H is injective on sorted triples at a given total; verified separately.
 int r=0; int good=1;
 for(int j=0;j<2;j++){
    int x=d[j][2]+d[j][3],p=d[j][1];
    if(!x||!p)good=0;
    r=8*r+min(x,p);
    sort(d[j]+1,d[j]+4);
    r=8*(r*8+d[j][1])+d[j][2];
 }
 return {r,good};
}
Trial test(W w,int s,int T,int W0){
 auto a=meter(w);int last=0,n0=w.size(),changes=0;
 for(int j=1;j<=T;j++){
    W z=step(w,law[s>0],s);
    auto b=meter(z);
    if(b!=a)last=j;
    if(j==T-W0)n0=z.size();
    if(j>T-W0)changes+=z.size()!=w.size();
    w.swap(z);a=b;
 }
 return {last,changes,int(w.size()),n0,a.second};
}
int main(int argc,char**argv){
 assert(argc==5);
 int n=atoi(argv[1]),T=atoi(argv[2]),w0=atoi(argv[3]);assert(n>0&&n<=6&&T>w0);
 law[1]=rule("048C15D92EA6FB73");law[0]=inv(law[1]);
 vector<pair<W,int>> seed;
 W z(n+1,0);
 function<void(int,int)> rec=[&](int t,int p){
   if(t>n){
     if(n%p)return;W w=z.substr(1);
     int h=0;for(int x:w)h|=x;
     if(!(h&5)||!(h&10))return;
     W u=rotmin(mirror(w));if(u<w)return;
     seed.emplace_back(w,p*(1+(u!=w)));return;
   }
   int start=z[t-p];for(int j=start;j<16;j++){z[t]=j;rec(t+1,j==start?p:t);}
 };
 rec(1,1);vector<array<Trial,2>> out(seed.size());
 #pragma omp parallel for schedule(dynamic,128)
 for(size_t i=0;i<seed.size();i++){
    for(int j=0;j<2;j++)out[i][j]=test(seed[i].first,2*j-1,T,w0);
 }
 ofstream head(string(argv[4])+"/trial"+to_string(n)+".csv");
 head<<"word,mass,sign,p,q,last_change,changes,N0,N\n";
 long long all=0,pass[2]={},moving[2]={},up[2]={},both=0; 
 for(int i=0;i<seed.size();i++){
   auto [w,m]=seed[i];all+=m;int pair=0;
   int a=0,b=0;for(int x:w){a+=bool(A(x));b+=bool(B(x));}
   for(int j=0;j<2;j++){
     Trial r=out[i][j];
     if(!r.valid||r.last>T-w0)continue;
     pass[j]+=m;
     if(r.changes)moving[j]+=m;
     if(r.n<=r.n0)continue;
     up[j]+=m;pair++;
     head<<hx(w)<<","<<m<<","<<2*j-1<<","<<a<<","<<b<<","<<r.last<<","<<r.changes<<","<<r.n0<<","<<r.n<<"\n";
   }
   if(pair==2)both+=m;
 }
 assert(all==((1LL<<(2*n))-1)*((1LL<<(2*n))-1));
 cout<<n<<","<<T<<","<<w0<<","<<seed.size()<<","<<all<<","<<pass[0]<<","<<pass[1]<<","<<moving[0]<<","<<moving[1]<<","<<up[0]<<","<<up[1]<<","<<both<<endl;
}
