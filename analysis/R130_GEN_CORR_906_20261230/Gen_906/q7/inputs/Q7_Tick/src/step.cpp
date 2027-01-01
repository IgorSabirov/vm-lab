#include <algorithm>
#include <cmath>
#include <vector>
#include <omp.h>
template<int C> void act(int n,const int *p,const int *idx,const double *v,const double *src,double *dst,double factor){
#pragma omp parallel for schedule(static)
 for(int i=0;i<n;i++){
  double g[C]={};
  for(int k=p[i];k<p[i+1];k++){
    const double a=v[k];const double* u=src+idx[k]*C;
#pragma omp simd
    for(int j=0;j<C;j++)g[j]+=a*u[j];
  }
  for(int j=0;j<C;j+=2){
   dst[i*C+j]=factor*g[j+1];dst[i*C+j+1]=-factor*g[j];
  }
 }
}
extern "C" double step(int n,int channels,const int *p,const int *idx,const double *v,double *arr,double dt,int L){
 const int m=n*channels;
 std::vector<double> a(arr,arr+m),b(m);
 for(int r=1;r<=L;r++){
   switch(channels){
#define ACT(C) case C:act<C>(n,p,idx,v,a.data(),b.data(),dt/r);break
    ACT(2);ACT(4);ACT(6);ACT(8);ACT(10);ACT(12);ACT(14);ACT(16);
    default:return -1;
   }
#pragma omp parallel for simd schedule(static)
   for(int i=0;i<m;i++)arr[i]+=b[i];
   a.swap(b);
 }
 double e=0;
 for(int i=0;i<m;i++)e+=a[i]*a[i];
 return std::sqrt(e);
}
