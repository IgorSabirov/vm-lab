#include "ring.hpp"
#include <cstdio>
#include <cstdlib>
#include <random>
#include <array>
#include <chrono>
#include <fstream>
#include <stdexcept>
using namespace model;
using ll=long long;
int main(int argc,char**argv){
 if(argc!=7){std::fprintf(stderr,"sweep output series n horizon batches rings_per_batch\n");return 2;}
 auto t0=std::chrono::steady_clock::now();
 setup();
 int series=std::atoi(argv[2]),n=std::atoi(argv[3]),T=std::atoi(argv[4]),B=std::atoi(argv[5]),M=std::atoi(argv[6]);
 assert(B>=1&&B<=65536&&M>=1&&T>=1&&n>=2&&n<1000000&&series>=1);
 std::vector<std::array<ll,4>> sums(B*T);
 #pragma omp parallel for schedule(dynamic,1)
 for(int b=0;b<B;++b){
   std::mt19937_64 rng((uint64_t(series)<<40)|(uint64_t(n)<<16)|unsigned(b));
   std::vector<byte>s(n);
   Ring r(n);
   for(int a=0;a<M;++a){
     for(int i=0;i<n;i+=8){
       uint64_t u=rng();
       for(int j=0;j<std::min(8,n-i);++j)s[i+j]=byte(u>>(8*j));
     }
     // Four complete copies. The step has no access to the other state or observers.
     for(int k=0;k<4;k++){
       r.set(s);int len=n;
       for(int t=0;t<T;t++){
         int next=r.apply(len,k);
         sums[b*T+t][k]+=next-len;
         len=next;
       }
     }
   }
 }
 std::ofstream out(argv[1]);out.exceptions(std::ofstream::failbit|std::ofstream::badbit);
 out<<"series,n,batch,m,t,Splus,Sminus,Gplus,Gminus\n";
 for(int i=0;i<B*T;++i){
   out<<series<<','<<n<<','<<i/T<<','<<M<<','<<1+i%T;
   for(ll x:sums[i])out<<','<<x;
   out<<'\n';
 }
 out.close();
 double sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
 std::printf("series %d n %d T %d rings %lld sites %lld seconds %.3f\n",series,n,T,1LL*B*M,1LL*B*M*n,sec);
}
