// Velocity Verlet. Free boundary identical particles, unit mass, LJ 12-6 shifted in force at 2.3 sigma.
#include <cmath>
#include <algorithm>
#include <vector>
#include <limits>
#include <cstring>
#ifdef __AVX512F__
#include <immintrin.h>
#endif
using namespace std;
constexpr double c=2.30, skin=.35, rc=c+skin;
struct LJ{
  int n; vector<double>x,y,z,px,py,pz,fx,fy,fz;
  vector<int> head,links,neigh,offset;
  double shift,cut;
  LJ(int size):n(size),x(n),y(n),z(n),px(n),py(n),pz(n),fx(n),fy(n),fz(n),links(n),offset(n+1){
    double l=pow(c,-6);shift=24*l*(1-2*l)/c;cut=4*l*(l-1);
    neigh.reserve(n*42);
  }
  void make_list(){
    // Bin all atoms, variable-sized open box. Fall back to direct rebuild for very distant outliers.
    px=x;py=y;pz=z;neigh.clear();
    auto X=minmax_element(x.begin(),x.end()),Y=minmax_element(y.begin(),y.end()),Z=minmax_element(z.begin(),z.end());
    const double xr=(*X.second-*X.first)/rc,yr=(*Y.second-*Y.first)/rc,zr=(*Z.second-*Z.first)/rc;
    bool grid=(xr+3)*(yr+3)*(zr+3)<4e6;
    auto add=[&](int i,int j){
      double a=x[i]-x[j],b=y[i]-y[j],d=z[i]-z[j];
      if(a*a+b*b+d*d<rc*rc)neigh.push_back(j);
    };
    if(grid){
      int nx=int(xr)+3,ny=int(yr)+3,nz=int(zr)+3,xy=nx*ny;
      head.assign(xy*nz,-1);
      for(int i=0;i<n;++i){
        int h=(int((x[i]-*X.first)/rc)+1)+nx*(int((y[i]-*Y.first)/rc)+1)+xy*(int((z[i]-*Z.first)/rc)+1);
        offset[i]=neigh.size();
        for(int k=h-xy;k<=h+xy;k+=xy)for(int m=k-nx;m<=k+nx;m+=nx)for(int u=m-1;u<=m+1;u++)
          for(int j=head[u];j>=0;j=links[j])add(i,j);
        links[i]=head[h];head[h]=i;
      }
    }else{
      for(int i=0;i<n;i++){offset[i]=neigh.size();for(int j=0;j<i;j++)add(i,j);}
    }
    offset[n]=neigh.size();
  }
  template<bool Energy> double eval(){
    fill(fx.begin(),fx.end(),0); fill(fy.begin(),fy.end(),0); fill(fz.begin(),fz.end(),0);
    double U=0;
    for(int i=0;i<n;i++){
      int j0=offset[i],end=offset[i+1];
      double sx=0,sy=0,sz=0;
#ifdef __AVX512F__
      if(!Energy && end-j0>=8){
        __m512d SX=_mm512_setzero_pd(),SY=SX,SZ=SX;
        __m512d X=_mm512_set1_pd(x[i]),Y=_mm512_set1_pd(y[i]),Z=_mm512_set1_pd(z[i]);
        for(;j0+8<=end;j0+=8){
          __m256i J=_mm256_loadu_si256((const __m256i*)&neigh[j0]);
          __m512d A=X-_mm512_i32gather_pd(J,x.data(),8);
          __m512d B=Y-_mm512_i32gather_pd(J,y.data(),8);
          __m512d D=Z-_mm512_i32gather_pd(J,z.data(),8);
          __m512d R=A*A+B*B+D*D;
          __mmask8 m=_mm512_cmp_pd_mask(R,_mm512_set1_pd(c*c),_CMP_LT_OQ);
          __m512d q=_mm512_set1_pd(1.)/R, l=q*q*q;
          __m512d g=_mm512_set1_pd(24.)*l*(_mm512_set1_pd(2.)*l-_mm512_set1_pd(1.))*q+_mm512_set1_pd(shift)/_mm512_sqrt_pd(R);
          g=_mm512_maskz_mov_pd(m,g);
          __m512d a=g*A,b=g*B,d=g*D;
          SX+=a;SY+=b;SZ+=d;
          // Each j appears only once for fixed i, hence no alias in these scatters.
          _mm512_i32scatter_pd(fx.data(),J,_mm512_i32gather_pd(J,fx.data(),8)-a,8);
          _mm512_i32scatter_pd(fy.data(),J,_mm512_i32gather_pd(J,fy.data(),8)-b,8);
          _mm512_i32scatter_pd(fz.data(),J,_mm512_i32gather_pd(J,fz.data(),8)-d,8);
        }
        sx=_mm512_reduce_add_pd(SX);sy=_mm512_reduce_add_pd(SY);sz=_mm512_reduce_add_pd(SZ);
      }
#endif
      for(;j0<end;j0++){
        int j=neigh[j0]; double a=x[i]-x[j],b=y[i]-y[j],d=z[i]-z[j];
        double r2=a*a+b*b+d*d;if(r2>=c*c)continue;
        double q=1/r2,l=q*q*q,r=sqrt(r2);
        double g=24*l*(2*l-1)*q+shift/r;
        if(Energy)U+=4*l*(l-1)-cut-(r-c)*shift;
        sx+=g*a;sy+=g*b;sz+=g*d;
        fx[j]-=g*a;fy[j]-=g*b;fz[j]-=g*d;
      }
      fx[i]+=sx;fy[i]+=sy;fz[i]+=sz;
    }
    return U;
  }
  void kick(double *v,double h){for(int i=0;i<n;i++){
    v[3*i]+=h*fx[i];v[3*i+1]+=h*fy[i];v[3*i+2]+=h*fz[i];
  }}
  bool drift(double *v,double dt){
    double maxd=0;
    for(int i=0;i<n;i++){
      x[i]+=dt*v[3*i];y[i]+=dt*v[3*i+1];z[i]+=dt*v[3*i+2];
      double a=x[i]-px[i],b=y[i]-py[i],d=z[i]-pz[i];
      double r=a*a+b*b+d*d;
      if(!isfinite(r))return false;
      maxd=max(maxd,r);
    }
    if(maxd>=.2499999*skin*skin)make_list();
    return true;
  }
  double ke(double *v){
    double out=0; for(int i=0;i<3*n;i++)out+=v[i]*v[i]; return .5*out;
  }
};
extern "C" int run_lj(int n,double *X,double *V,double dt,int stride,int blocks,int save,int warm,double temp,double alpha,double*xs,double*vs,double*th){
  LJ a(n); vector<double> v(V,V+3*n);
  for(int i=0;i<n;i++){a.x[i]=X[3*i];a.y[i]=X[3*i+1];a.z[i]=X[3*i+2];}
  auto record=[&](){
    for(int i=0;i<n;i++){*xs++=a.x[i];*xs++=a.y[i];*xs++=a.z[i];}
    memcpy(vs,v.data(),sizeof(double)*3*n);vs+=3*n;
  };
  a.make_list();
  double U=a.eval<true>(),E=U+a.ke(v.data());
  if(!isfinite(E))return 1;
  record();
  for(int j=1;j<=blocks;j++){
    for(int s=0;s<stride;s++){
      a.kick(v.data(),dt*.5);
      if(!a.drift(v.data(),dt))return 2;
      if(s+1==stride)U=a.eval<true>();else a.eval<false>();
      a.kick(v.data(),dt*.5);
    }
    double mean[3]={0,0,0};
    for(int i=0;i<n;i++)for(int k=0;k<3;k++)mean[k]+=v[3*i+k];
    for(auto &w:mean)w/=n;
    double T=0;
    for(int i=0;i<n;i++)for(int k=0;k<3;k++){double w=v[3*i+k]-mean[k];T+=w*w;}
    T/=3*n-3;
    double e=U+a.ke(v.data()),target=j<=warm?temp:.055;
    if(!isfinite(e)||!isfinite(T)|| (alpha && T<=0))return 3;
    double factor=1.;
    if(alpha){
      factor=sqrt(1+(j<=warm?alpha:.6)*(target/T-1));
      for(int i=0;i<n;i++)for(int k=0;k<3;k++)v[3*i+k]=mean[k]+(v[3*i+k]-mean[k])*factor;
    }
    *th++=j;*th++=factor;*th++=T;*th++=target;*th++=E;*th++=e;
    E=U+a.ke(v.data());*th++=E;
    if(j%save==0 || j==blocks)record();
  }
  return 0;
}
