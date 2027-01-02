// PR333 classical trajectories. Cell = (upper << 4) + lower, no marks.
#include <cstdint>
#include <cstdlib>
#include <cstdio>
#include <cstring>
#include <array>
#include <algorithm>
#include <vector>
#include <cassert>
#include <utility>
using Byte=std::uint8_t;
using I=std::int64_t;
static Byte interaction[2][4][16],paint[2][2][256];
int mirror(int x){return ((x&5)<<1)+((x&10)>>1);}
extern "C" void prepare(){
  int perm[2][2][16];
  for(int s=0;s<2;s++)for(int dir=0;dir<2;dir++){
    for(int x=0;x<16;x++)perm[s][dir][x]=x;
    for(auto cycle: {std::array<int,4>{2,1,9,6},std::array<int,4>{10,5,13,14}})
      for(int j=0;j<4;j++){
        int x=cycle[j],y=cycle[(j+1)%4];
        if(dir)x=mirror(x),y=mirror(y);
        if(s)std::swap(x,y);
        perm[s][dir][x]=y;
      }
  }
  for(int s=0;s<2;s++)for(int k=0;k<4;k++)for(int u=0;u<16;u++){
    int y=u;
    for(int t=0;t<2;t++){
      int dir=t^s;
      if(k&(1<<dir))y=perm[s][dir][y];
    }
    assert(((y&3)==3)==((u&3)==3));
    interaction[s][k][u]=y;
  }
  for(int s=0;s<2;s++)for(int g=0;g<2;g++)for(int x=0;x<256;x++){
    int v=x>>4;
    int y=(v&3)*4+v/4;
    if(g&&(v&5)&&(v&10))y^=v&(s?3:12);
    paint[s][g][x]=(y<<4)|(x&15);
  }
  for(int g=0;g<2;g++)for(int x=0;x<256;x++)assert(paint[1][g][paint[0][g][x]]==x);
}
static inline bool pairable(Byte a,Byte b){
  return (a==0x10&&b==0x20)||(a==0x80&&b==0x40);
}
template<int s> static inline void lower(Byte*z,int m){
  // The two collision sweeps preserve both neighbour gate flags.
  bool left=(z[m-1]&3)==3;
  for(int i=0;i<m;++i){
    Byte v=z[i];int right=(z[i+1<m?i+1:0]&3)==3;
    z[i]=(v&240)+interaction[s][2*right+left][v&15];left=(v&3)==3;
  }
}
static inline int rewrite(Byte*z,int m,Byte*r){
  int k=0;
  // A pair crossing the cut is emitted at its left parent, the last site.
  for(int i=pairable(z[m-1],z[0]);i<m;){
    Byte a=z[i],b=z[i+1<m?i+1:0];
    if(a==0x30){r[k++]=0x10;r[k++]=0x20;}
    else if(a==0xc0){r[k++]=0x80;r[k++]=0x40;}
    else if(pairable(a,b)){r[k++]=a|b;++i;}
    else r[k++]=a;
    ++i;
  }
  return k;
}
template<int s,int g> static inline int advance(Byte*z,Byte*tmp,int m){
  const auto p=paint[s][g];
  if constexpr(s==0){
    lower<0>(z,m);
    m=rewrite(z,m,tmp);
    for(int i=0;i<m;i++)z[i]=p[(tmp[i]&170)|(tmp[i+1<m?i+1:0]&85)];
  }else{
    auto first=p[z[0]],v=first;
    for(int i=0;i<m;i++){
      Byte w=i+1<m?p[z[i+1]]:first;
      tmp[i]=(v&85)|(w&170);v=w;
    }
    m=rewrite(tmp,m,z);
    lower<1>(z,m);
  }
  return m;
}
extern "C" int tick(Byte*z,Byte*r,int m,int s,int g){
  if(g)return s?advance<1,1>(z,r,m):advance<0,1>(z,r,m);
  return s?advance<1,0>(z,r,m):advance<0,0>(z,r,m);
}
template<int n,int s,int g> std::vector<I> run(int T,bool compress){
  const unsigned total=1u<<(8*n);
  std::vector<I> ans(T+1);
  std::vector<std::vector<I>> future(T+1);
  std::vector<int> d(T+1);
  // Each split consumes an upper A and a B in the current step.
  // Their total numbers are conserved, so each step adds at most n sites.
  std::vector<Byte> z(n*(T+2)),tmp(z.size());
  I reps=0,count=0,steps=0,repeated=0;
  int maxlen=0;
  for(unsigned code=0;code<total;code++){
    unsigned p=(code>>8)|((code&255)<<(8*(n-1)));
    if(code>p)continue;
    if constexpr(n==3){unsigned q=(p>>8)|((p&255)<<16);if(code>q)continue;}
    I wt=p==code?1:n;
    count+=wt;reps++;
    for(int j=0;j<n;j++)z[j]=Byte(code>>(8*j));
    Byte saved[n];memcpy(saved,z.data(),n);
    int m=n;
    for(int t=1;t<=T;t++){
      int k=advance<s,g>(z.data(),tmp.data(),m);
      assert(1<=k&&k<=m+n);
      d[t]=k-m;
      ans[t]+=d[t]*wt;
      m=k;maxlen=std::max(k,maxlen);
      if(compress&&t<T&&m==n&&!memcmp(saved,z.data(),n)){
        if(future[t].empty())future[t].resize(std::min(t,T-t)+1,0);
        auto& f=future[t];for(unsigned j=1;j<f.size();j++)f[j]+=d[j]*wt;
        repeated+=wt;steps+=t;
        break;
      }
      if(t==T)steps+=T;
    }
  }
  for(int p=1;p<T;p++)if(!future[p].empty()){
    for(int t=p+1;t<=T;t++)ans[t]+=future[p][1+(t-1)%p];
  }
  assert(count==total&&reps==(total-256)/n+256);
  printf("n=%d %c%c reps=%lld inputs=%lld steps_evaluated=%lld early_exact_returns=%lld max_length=%d\n",
    n,s?'-':'+',g?'G':'S',(long long)reps,(long long)count,(long long)steps,(long long)repeated,maxlen);fflush(stdout);
  return ans;
}
template<int n> void all(int T,bool c){
  auto GP=run<n,0,1>(T,c),GM=run<n,1,1>(T,c);
  auto SP=run<n,0,0>(T,c),SM=run<n,1,0>(T,c);
  printf("t,inputs,d_plus_S,d_minus_S,d_plus_G,d_minus_G,gap_S,gap_G,cum_plus_S,cum_minus_S,cum_plus_G,cum_minus_G,cum_gap_S,cum_gap_G\n");
  I sp=0,sm=0,gp=0,gm=0;
  for(int t=1;t<=T;t++){
    I u=SP[t],v=SM[t],x=GP[t],y=GM[t];
    sp+=u;sm+=v;gp+=x;gm+=y;
    printf("%d,%u",t,1u<<(8*n));
    for(I w:{u,v,x,y,v-u,y-x,sp,sm,gp,gm,sm-sp,gm-gp})printf(",%lld",(long long)w);
    printf("\n");
  }
}
int main(int argc,char**argv){
  assert(argc>=3);prepare();
  int n=atoi(argv[1]),T=atoi(argv[2]);assert((n==2||n==3)&&T>=1&&T<=16384);
  if(n==2)all<2>(T,argc==3);else all<3>(T,argc==3);
  return 0;
}
