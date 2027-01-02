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
