#include "ring.hpp"
#include <random>
#include <cstdio>
#include <string>
#include <chrono>
#include <filesystem>
#include <cstdlib>
using namespace model;
int main(int argc,char**argv){
 if(argc<2){fprintf(stderr,"extend directory [start=0] [stop=256] [n=16384] [T=8192] [m=4] [seed=906003]\n");return 2;}
 auto arg=[&](int i,int d){return argc>i?atoi(argv[i]):d;};
 int beg=arg(2,0),end=arg(3,256),n=arg(4,16384),T=arg(5,8192),M=arg(6,4),seed=arg(7,906003);
 assert(0<=beg && end<=65536 && n>0 && n<1000000 && T>=1 && M>0);
 std::filesystem::create_directories(argv[1]);
 setup();double start=std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
 #pragma omp parallel for schedule(dynamic,1)
 for(int b=beg;b<end;b++){
   std::mt19937_64 g((uint64_t(seed)<<40)|(uint64_t(n)<<16)|unsigned(b));
   std::vector<byte>s(n);Ring r(n);std::vector<int32_t> vals(M*4*T);
   for(int a=0;a<M;a++){
     for(int i=0;i<n;i+=8){
       uint64_t x=g();
       for(int j=0;j<std::min(n-i,8);j++)s[i+j]=byte(x>>(8*j));
     }
     for(int k=0;k<4;k++){
       r.set(s);int len=n;
       for(int t=0;t<T;t++){
         int next=r.apply(len,k);
         vals[(a*4+k)*T+t]=next-len;
         len=next;
       }
     }
   }
   auto path=std::string(argv[1])+"/"+std::to_string(b)+".bin";auto tmp=path+".part";
   FILE *f=fopen(tmp.c_str(),"wb");if(!f||fwrite(vals.data(),4,vals.size(),f)!=vals.size()||fclose(f))abort();
   std::filesystem::rename(tmp,path);
   double dt=std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count()-start;
   printf("batch %d seconds %.2f\n",b,dt);fflush(stdout);
 }
}
