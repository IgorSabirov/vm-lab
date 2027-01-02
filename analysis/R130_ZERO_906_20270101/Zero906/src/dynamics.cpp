#ifdef LONGVEC
#include <immintrin.h>
#endif
// Velocity Verlet, equal masses, force-shifted Lennard-Jones. No measurement feeds back.
#include <cmath>
#include <algorithm>
#include <vector>
#include <cstring>
using namespace std;
constexpr int N=256,D=N*3,cap=N*(N-1)/2;
constexpr double rc=2.3,skin=.26;
struct System{
 double L,u,vir,fc,uc;
 double prev[D],acc[D],dx[cap],dy[cap],dz[cap];
 int ii[cap],jj[cap],ne=0;
 double sx[cap],sy[cap],sz[cap];
 System(double l):L(l){
  double a=pow(rc,-6);uc=4*a*(a-1);fc=24*a*(2*a-1)/rc;
 }
 void force(double* x){
  bool re=!ne;
  for(int i=0;!re&&i<D;i+=3){
   double a=x[i]-prev[i],b=x[i+1]-prev[i+1],c=x[i+2]-prev[i+2];
   re=(a*a+b*b+c*c>=.25*skin*skin);
  }
  if(re){
   copy(x,x+D,prev);ne=0;
   for(int i=0;i<D;i+=3)for(int j=0;j<i;j+=3){
    double a=x[i]-x[j],b=x[i+1]-x[j+1],c=x[i+2]-x[j+2];
    double e=L*nearbyint(a/L),f=L*nearbyint(b/L),g=L*nearbyint(c/L);
    a-=e;b-=f;c-=g;
    if(a*a+b*b+c*c<(rc+skin)*(rc+skin)){
     ii[ne]=i;jj[ne]=j;sx[ne]=e;sy[ne]=f;sz[ne]=g;ne++;
    }
   }
  }
  double U=0,V=0;
  int offset=0;
#ifdef LONGVEC
  const __m512d C=_mm512_set1_pd(rc);
  __m512d U8=_mm512_setzero_pd(),V8=U8;
  for(;offset+8<=ne;offset+=8){
   const int k=offset;
   const auto i=_mm256_loadu_si256((const __m256i*)(ii+k)),j=_mm256_loadu_si256((const __m256i*)(jj+k));
   auto dist=[&](int l, double *shift){
    return _mm512_i32gather_pd(i,x+l,8)-_mm512_i32gather_pd(j,x+l,8)-_mm512_loadu_pd(shift+k);
   };
   __m512d a=dist(0,sx),b=dist(1,sy),c=dist(2,sz);
   __m512d r2=a*a+b*b+c*c, r=_mm512_sqrt_pd(r2),s=_mm512_set1_pd(1.)/r2,t=s*s*s;
   auto ok=_mm512_cmp_pd_mask(r2,C*C,_CMP_LT_OQ);
   auto ones=_mm512_set1_pd(1.),fc8=_mm512_set1_pd(fc);
   auto m=_mm512_maskz_mov_pd(ok,_mm512_set1_pd(24.)*t*(t+t-ones)-fc8*r);
   U8+=_mm512_maskz_mov_pd(ok,_mm512_set1_pd(4.)*t*(t-ones)-_mm512_set1_pd(uc)+fc8*(r-C));
   V8+=m;m*=s;_mm512_storeu_pd(dx+k,m*a);_mm512_storeu_pd(dy+k,m*b);_mm512_storeu_pd(dz+k,m*c);
  }
  U=_mm512_reduce_add_pd(U8);V=_mm512_reduce_add_pd(V8);
#endif
  for(int k=offset;k<ne;++k){
   int i=ii[k],j=jj[k];
   double a=x[i]-x[j]-sx[k],b=x[i+1]-x[j+1]-sy[k],c=x[i+2]-x[j+2]-sz[k];
   double r2=a*a+b*b+c*c,r=sqrt(r2),s=1./r2,t=s*s*s;
   double m=(r2<rc*rc)?(24*t*(2*t-1)-fc*r):0.;
   U+=(r2<rc*rc)?4*t*(t-1)-uc+fc*(r-rc):0.;
   V+=m;
   m*=s;dx[k]=m*a;dy[k]=m*b;dz[k]=m*c;
  }
  fill(acc,acc+D,0.);
  for(int k=0;k<ne;++k){
   int i=ii[k],j=jj[k];
   acc[i]+=dx[k];acc[i+1]+=dy[k];acc[i+2]+=dz[k];
   acc[j]-=dx[k];acc[j+1]-=dy[k];acc[j+2]-=dz[k];
  }
  u=U;vir=V;
 }
 void step(double *x,double *v,double h){
  for(int i=0;i<D;++i){v[i]+=.5*h*acc[i];x[i]+=h*v[i];}
  force(x);
  for(int i=0;i<D;++i)v[i]+=.5*h*acc[i];
 }
};
extern "C" System* create(double L,double*x){auto p=new System(L);p->force(x);return p;}
extern "C" void destroy(System*p){delete p;}
// Passive acquisition. One trajectory per process. Does not change the integrator.
static double* record=nullptr;
extern "C" void acquire(double* r){record=r;}
// Each row = potential, relative kinetic, smooth pressure, core speed, COM energy, work.
extern "C" void block(System* p,double*x,double*v,double h,int ns,int stride,
                     const int*core,double*dw,double*out,int undo){
 for(int k=0;k<ns;k++){
  if(undo)for(int m=0;m<stride;m++)p->step(x,v,h);
  double w=0,s=dw[k]*256./243.;
  if(s!=0)for(int i=0;i<N;i++)if(!core[i]){
     w+=s*(v[3*i]+.5*s);v[3*i]+=s;}
  if(undo)continue;
  double a=0,b=0,c=0,g=0,q=0;
  for(int i=0;i<D;i+=3){
    a+=v[i];b+=v[i+1];c+=v[i+2];
    g+=core[i/3]*v[i];q+=v[i]*v[i]+v[i+1]*v[i+1]+v[i+2]*v[i+2];
  }
  if(record)for(int i=0;i<D;i+=3)*record++=v[i]-a/N;
  double com=(a*a+b*b+c*c)/N;
  *out++=p->u;*out++=.5*(q-com);*out++=(q-com+p->vir)/(3.*p->L*p->L*p->L);
  *out++=g/13.;*out++=.5*com;*out++=w;
  for(int m=0;m<stride;m++)p->step(x,v,h);
 }
}
