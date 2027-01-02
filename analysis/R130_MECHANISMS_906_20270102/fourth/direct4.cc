// All 2^32 raw states via representatives of cyclic orbits of size 1, 2, or 4.
// The transition implementation is independent of the analytic word count.
#define main small_program
#include "small.cc"
#undef main
template<int s,int g> inline void path(unsigned x,int wt,long long* total) {
  Byte z[32],tmp[32];
  for(int j=0;j<4;++j)z[j]=x>>(8*j);
  int n=4;
  for(int t=0;t<4;++t){
    int m=advance<s,g>(z,tmp,n);
    total[t]+=wt*(m-n);
    n=m;
  }
}
int main(){
 prepare();
 long long a[16]={},mass=0,reps=0;
 #pragma omp parallel for reduction(+:a[:16],mass,reps) schedule(dynamic,8)
 for(int hi=0;hi<65536;hi++){
   const unsigned h=hi>>8;
   if((hi&255)<h)continue;
   for(unsigned u=h;u<256;++u)for(unsigned v=h;v<256;++v){
    const unsigned x=(unsigned(hi)<<16)|(u<<8)|v;
    unsigned b=(x>>16)|(x<<16);
    if((x<<8|x>>24)<x||b<x||(x>>8|x<<24)<x)continue;
    int wt=b!=x?4:((x<<8|x>>24)==x?1:2);
    mass+=wt;++reps;
    path<0,0>(x,wt,a);path<1,0>(x,wt,a+4);
    path<0,1>(x,wt,a+8);path<1,1>(x,wt,a+12);
   }
 }
 assert(mass==4294967296LL);
 std::printf("n=4 weighted starts %lld representatives %lld\n",mass,reps);
 for(int j=0;j<4;j++)std::printf("%c%c d1 %lld d2 %lld d3 %lld d4 %lld\n","SG"[j/2],"+-"[j%2],a[j*4],a[j*4+1],a[j*4+2],a[j*4+3]);
}
