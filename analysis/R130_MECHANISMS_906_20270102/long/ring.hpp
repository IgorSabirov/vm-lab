#pragma once
#include <cstdint>
#include <vector>
#include <cstring>
#include <cassert>
#include <algorithm>
#if defined(__AVX512BW__) && !defined(SCALAR)
#include <immintrin.h>
#define FAST906
#endif
// A byte is w*16+b. A is 0x55 and B is 0xAA. Orientation is kernel.py's.
namespace model {
using byte=uint8_t;
static byte dr[16]={0,9,1,3,4,13,2,7,8,6,5,11,12,14,10,15},dl[16];
static byte ctab[4][16];
static void setup(){
 for(int i=0;i<16;++i){
   dl[dr[i]]=i;
   int t=(i&3)*4+i/4;
   ctab[0][i]=ctab[1][i]=t;
   ctab[2][i]=t^((i&5)&&(i&10)?i&12:0);
   ctab[3][i]=t^((i&5)&&(i&10)?i&3:0);
 }
 for(int i=0;i<16;++i)assert(ctab[3][ctab[2][i]]==i);
}
inline bool merge(int x,int y){return (x==1&&y==2)||(x==8&&y==4);}
inline void ends(byte* a,int n){a[n]=a[0];a[-1]=a[n-1];}
#ifdef FAST906
using Z=__m512i;
inline Z get(const byte*p){return _mm512_loadu_si512(p);}
inline void put(byte*p,Z z){_mm512_storeu_si512(p,z);}
inline Z spl(int x){return _mm512_set1_epi8(x);}
inline Z table(const byte*t){return _mm512_broadcast_i32x4(_mm_loadu_si128((const __m128i*)t));}
inline Z colors(Z z,Z lut){return (z&spl(240))|_mm512_shuffle_epi8(lut,z&spl(15));}
inline Z collide(Z prev,Z x,Z next,Z pos,Z neg){
 auto l=_mm512_cmpeq_epi8_mask(prev&spl(48),spl(48));
 auto r=_mm512_cmpeq_epi8_mask(next&spl(48),spl(48));
 auto h=_mm512_srli_epi16(x,4)&spl(15);
 auto newv=_mm512_mask_mov_epi8(h,l&~r,_mm512_shuffle_epi8(pos,h));
 newv=_mm512_mask_mov_epi8(newv,r&~l,_mm512_shuffle_epi8(neg,h));
 return (x&spl(15))|_mm512_slli_epi16(newv,4);
}
#endif
// D and I commute since D acts between two non-vacant adjacent lower sites
// and I replaces only runs of vacant sites by nonempty runs of vacant sites.
template<bool back> inline int structure(byte *a,int n,byte*y){
 ends(a,n);
 const byte *L=back?dl:dr,*R=back?dr:dl;
 int m=0;
#ifdef FAST906
 const Z lp=table(L),rp=table(R);
 for(int i=0;i<n;i+=64){
  Z u=get(a+i-1),x=get(a+i),v=get(a+i+1);
  Z z=collide(u,x,v,lp,rp);
  uint64_t s=_mm512_cmpeq_epi8_mask(x,spl(3))|_mm512_cmpeq_epi8_mask(x,spl(12));
  uint64_t j=(_mm512_cmpeq_epi8_mask(x,spl(1))&_mm512_cmpeq_epi8_mask(v,spl(2)))|
             (_mm512_cmpeq_epi8_mask(x,spl(8))&_mm512_cmpeq_epi8_mask(v,spl(4)));
  uint64_t k=(_mm512_cmpeq_epi8_mask(u,spl(1))&_mm512_cmpeq_epi8_mask(x,spl(2)))|
             (_mm512_cmpeq_epi8_mask(u,spl(8))&_mm512_cmpeq_epi8_mask(x,spl(4)));
  int d=std::min(n-i,64);
  uint64_t special=(s|j|k) & (~0ULL>>(64-d));
  if(!special){put(y+m,z);m+=d;continue;}
  alignas(64) byte tmp[64];put(tmp,z);
  int offset=0;
  while(special){
    int q=__builtin_ctzll(special);special&=special-1;
    int len=q-offset;if(len) {std::memcpy(y+m,tmp+offset,len);m+=len;}
    offset=q+1;
    if(tmp[q]==3){y[m++]=1;y[m++]=2;}
    else if(tmp[q]==12){y[m++]=8;y[m++]=4;}
    else if(tmp[q]==1||tmp[q]==8)y[m++]=tmp[q]==1?3:12;
  }
  if(d>offset){std::memcpy(y+m,tmp+offset,d-offset);m+=d-offset;}
 }
#else
 for(int i=0;i<n;i++){
   int u=a[i-1],x=a[i],v=a[i+1],w=x/16;
   if(x==3){y[m++]=1;y[m++]=2;}
   else if(x==12){y[m++]=8;y[m++]=4;}
   else if(merge(x,v))y[m++]=x|v;
   else if(!merge(u,x)){
     if((u&48)==48)w=L[w];
     if((v&48)==48)w=R[w];
     y[m++]=w*16+x%16;
   }
 }
#endif
 return m;
}
template<bool back> inline void slide(byte*a,int n,byte*y,const byte*c){
 ends(a,n);
#ifdef FAST906
 const Z lut=table(c);
 for(int i=0;i<n;i+=64){
   Z x=get(a+i),v=get(a+i+1);
   if constexpr(back)put(y+i,(colors(x,lut)&spl(85))|(colors(v,lut)&spl(170)));
   else put(y+i,colors((x&spl(170))|(v&spl(85)),lut));
 }
#else
 for(int i=0;i<n;i++){
   auto col=[c](int x){return c[x%16]|(x&240);};
   if constexpr(back)y[i]=(col(a[i])&85)|(col(a[i+1])&170);
   else y[i]=col((a[i]&170)|(a[i+1]&85));
 }
#endif
}
struct Ring{
 std::vector<byte> a,h;
 explicit Ring(int n):a(4*n+192),h(4*n+192){}
 byte* data(){return a.data()+1;}
 void set(const std::vector<byte>&s){std::copy(s.begin(),s.end(),data());}
 template<bool back> int step(int n,int law){
   if((int)a.size()<2*n+132){a.resize(4*n+192);h.resize(4*n+192);}
   byte *x=data(),*z=h.data()+1;
   if constexpr(back){slide<true>(x,n,z,ctab[law+1]);return structure<true>(z,n,x);}
   else {int m=structure<false>(x,n,z);slide<false>(z,m,x,ctab[law]);return m;}
 }
 int apply(int n,int k){return k&1?step<true>(n,k&2):step<false>(n,k&2);}
};
}
