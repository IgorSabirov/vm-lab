#include "word.hpp"
#include <omp.h>
// Encode prime exponents of 2^(nJ) exactly; at most eight active entries per port.
using U=uint64_t;
U C[128];U big[128][9][9][17]={};
void setup(){
 init();
 for(int i=1;i<128;i++)C[i]=fp[i][0]+(U(fp[i][1])<<12)+(U(fp[i][2])<<24)+(U(fp[i][3])<<36);
 for(int n=1;n<128;n++){
   map<Val,int> seen;
   for(int a=0;a<=min(n,8);a++)for(int b=0;b<=min(n,8);b++)for(int z=max(a,b);z<=min(a+b,n);z++){
      Val p={};for(int j=4;j<31;j++)p[j]=fp[n][j]+fp[n-z][j]-fp[n-a][j]-fp[n-b][j];
      // The only counts exceeding 8 are those of zero and (zero,zero).
      int i=seen.emplace(p,int(seen.size()+1)).first->second;
      big[n][a][b][z]=U(i)<<48;
   }
 }
}
W sig(const W&w){
 int n=w.size();assert(n<=127);
 int ac[4]={},bc[4]={},a=0,b=0;
 for(int x:w){ac[A(x)]++;bc[B(x)]++;a+=!!A(x);b+=!!B(x);}
 assert(a<=8&&b<=8);
 U start=0x800800800800ULL+C[n];
 for(int j=0;j<4;j++)start-=C[ac[j]]+C[bc[j]];
 W key(n*8,'\0');
 for(int d=0;d<n;d++){
   int c[16]={};nj(w,d,c);
   U u=start+big[n][a][b][n-c[0]];
   for(int x:c)u+=C[x];
   memcpy(&key[8*d],&u,8);
 }
 return key;
}
struct input{W w,o,g;int mass;};
using domain=vector<input>;
domain domain_for(int n,array<int,4> weights,bool fold){
 vector<int> layer[4];for(int i=0;i<4;i++)for(int x=0;x<(1<<n);x++)if(__builtin_popcount(x)==weights[i])layer[i].push_back(x);
 domain items;W w(n,0);
 for(int a:layer[0])for(int b:layer[1])for(int c:layer[2])for(int d:layer[3]){
    for(int i=0;i<n;i++)w[i]=((a>>i)&1)+2*((b>>i)&1)+4*((c>>i)&1)+8*((d>>i)&1);
    int c0=1;bool good=true;
    for(int i=1;i<n;i++){
      if(w[i]<w[0]){good=false;break;}
      if(w[i]==w[0]){
        int j=0;for(;j<n&&w[(i+j)%n]==w[j];j++);
        if(j==n){c0++;continue;}
        if(w[(i+j)%n]<w[j]){good=false;break;}
      }
    }
    if(!good)continue;
    int count=n/c0;
    if(fold){
       W z=rotmin(mirror(w));
       if(z<w)continue;
       if(z>w)count*=2;
    }
    items.push_back({w,sig(w),geometry(w),count});
 }
 unsigned long long all=0;for(auto&u:items)all+=u.mass;
 assert(all==(unsigned long long)layer[0].size()*layer[1].size()*layer[2].size()*layer[3].size());return items;
}
struct record{W cur,goal;int source,group;};
struct block{int first=-1,num=0;unsigned flags=0;};
