#include <vector>
#include <omp.h>
#include <cmath>
#include <algorithm>
#ifdef __AVX512F__
#include <immintrin.h>
#endif
using namespace std;
// Newton's third law accumulated at both ends, one evaluation per mass pair.
extern "C" void mutual(int n,int first,const double* r,double* out){
 const double *x=r,*y=x+n,*z=y+n,*w=z+n;
 int nth=omp_get_max_threads();
 vector<double> loc(nth*3*n);
 #pragma omp parallel
 {
 int id=omp_get_thread_num();
 double *a=loc.data()+id*3*n,*b=a+n,*c=b+n;
 #pragma omp for schedule(dynamic,16)
 for(int i=first;i<n;++i){
    double ax=0,ay=0,az=0;
    int j=0;
#ifdef __AVX512F__
    auto A=_mm512_setzero_pd(),B=A,C=A;
    const auto X=_mm512_set1_pd(x[i]),Y=_mm512_set1_pd(y[i]),Z=_mm512_set1_pd(z[i]),W=_mm512_set1_pd(w[i]);
    const auto one=_mm512_set1_pd(1.),half=_mm512_set1_pd(.5);
    for(;j+7<i;j+=8){
      auto dx=_mm512_loadu_pd(x+j)-X,dy=_mm512_loadu_pd(y+j)-Y,dz=_mm512_loadu_pd(z+j)-Z;
      auto s=dx*dx+dy*dy+dz*dz;
      auto u=_mm512_rsqrt14_pd(s);
      u=u+half*u*(one-(s*u)*u);u=u+half*u*(one-(s*u)*u);
      auto f=(W*_mm512_loadu_pd(w+j))*(u*u*u);
      A+=dx*f;B+=dy*f;C+=dz*f;
      _mm512_storeu_pd(a+j,_mm512_loadu_pd(a+j)-dx*f);
      _mm512_storeu_pd(b+j,_mm512_loadu_pd(b+j)-dy*f);
      _mm512_storeu_pd(c+j,_mm512_loadu_pd(c+j)-dz*f);
    }
    ax=_mm512_reduce_add_pd(A);ay=_mm512_reduce_add_pd(B);az=_mm512_reduce_add_pd(C);
#endif
    for(;j<i;j++){
      double dx=x[j]-x[i],dy=y[j]-y[i],dz=z[j]-z[i],s=dx*dx+dy*dy+dz*dz;
      double f=w[j]*w[i]/(s*sqrt(s));
      ax+=dx*f;ay+=dy*f;az+=dz*f;
      a[j]-=dx*f;b[j]-=dy*f;c[j]-=dz*f;
    }
    a[i]+=ax;b[i]+=ay;c[i]+=az;
 }
 }
 #pragma omp parallel for
 for(int j=0;j<3*n;j++){
   double f=0;for(int id=0;id<nth;id++) f+=loc[id*3*n+j];
   out[j]=f;
 }
}
// Include board-to-meter and meter-to-meter forces directly.
extern "C" void cross(int n,int nm,const double*r,double*out){
 const double *x=r,*y=x+n,*z=y+n,*w=z+n;
 double *a=out,*b=a+n,*c=b+n;
 int m=n-nm;
 #pragma omp parallel for
 for(int j=0;j<m;j++)a[j]=b[j]=c[j]=0;
 for(int i=m;i<n;i++){
    double ax=0,ay=0,az=0;
    #pragma omp parallel for simd reduction(+:ax,ay,az)
    for(int j=0;j<i;j++){
        double dx=x[j]-x[i],dy=y[j]-y[i],dz=z[j]-z[i],s=dx*dx+dy*dy+dz*dz;
        double f=w[j]*w[i]/(s*sqrt(s));
        ax+=dx*f;ay+=dy*f;az+=dz*f;
        a[j]-=dx*f;b[j]-=dy*f;c[j]-=dz*f;
    }
    a[i]=ax;b[i]=ay;c[i]=az;
 }
}
