// All 2^32 raw states via representatives of cyclic orbits of size 1, 2, or 4.
// The transition implementation is independent of the analytic word count.
#include "small.hpp"
template<int s,int g> inline void path(unsigned x,int wt,long long* total,int n=4) {
  Byte z[20],tmp[20];
  for(int j=0;j<n;++j)z[j]=x>>(8*j);
  for(int t=0;t<3;++t){
    int m=advance<s,g>(z,tmp,n);
    total[t]+=wt*(m-n);
    n=m;
  }
}
int main(int argc, char **argv){
 if(argc>2)return 2;
 int size=argc==1?4:std::atoi(argv[1]);
 if(size<2||size>4)return 2;
 prepare();
 long long a[12]={},mass=0,reps=0;
 if(size<4){
   // Exhaust all indexed words. No symmetry reduction for these controls.
   for(unsigned x=0;x<(1u<<(8*size));x++){
     path<0,0>(x,1,a,size);path<1,0>(x,1,a+3,size);
     path<0,1>(x,1,a+6,size);path<1,1>(x,1,a+9,size);
     ++mass;
   }
   assert(mass==(1LL<<(8*size)));
   std::printf("n=%d indexed starts %lld\n",size,mass);
 }else{
 #pragma omp parallel for reduction(+:a[:12],mass,reps) schedule(dynamic,8)
 for(int hi=0;hi<65536;hi++){
   const unsigned h=hi>>8;
   if((hi&255)<h)continue;
   for(unsigned u=h;u<256;++u)for(unsigned v=h;v<256;++v){
    const unsigned x=(unsigned(hi)<<16)|(u<<8)|v;
    unsigned b=(x>>16)|(x<<16);
    if((x<<8|x>>24)<x||b<x||(x>>8|x<<24)<x)continue;
    int wt=b!=x?4:((x<<8|x>>24)==x?1:2);
    mass+=wt;++reps;
    path<0,0>(x,wt,a);path<1,0>(x,wt,a+3);
    path<0,1>(x,wt,a+6);path<1,1>(x,wt,a+9);
   }
 }
 assert(mass==4294967296LL);
 std::printf("n=4 weighted starts %lld representatives %lld\n",mass,reps);
 }
 for(int j=0;j<4;j++)std::printf("%c%c d1 %lld d2 %lld d3 %lld\n","SG"[j/2],"+-"[j%2],a[j*3],a[j*3+1],a[j*3+2]);
}
