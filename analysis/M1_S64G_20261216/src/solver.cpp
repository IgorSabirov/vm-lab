// w = u + M^{-1} E b sin(q). The three fields are w_A, free S, w_S-w_A-free S.
// In the G=0 control the third field is identically zero by reflection.
#include "mech.cpp"
#include <cstdio>
#include <cstdlib>
#include <array>
#include <stdexcept>
using Vec=vector<double>;
constexpr double mp=.2776, vstart=7.911928892887589, G0=6.67430e-11;
const double diag=6*Ke*arm/(mp*mp);
struct QV{Pair q,v;};
struct FT{Pair a,t;};
using Ang=array<QV,7>;
using Drive=array<FT,7>;
inline QV add(QV x,double c,QV y){return {x.q+c*y.q,x.v+c*y.v};}
inline QV rate(int j,QV y,FT ext){
 Pair Q=y.q,V=y.v,S=sine(Q),h=arm*cosine(Q),z=th(20.*V);
 Pair win=th(20.*(Q*z)+Pair{3.84,0})-th(20.*(Q*z)-Pair{5.46,0});
 double r=j<3?1.006:j==3?1.:.994;
 Pair tau=(arm*9.81*r*r)*S-2.4e-6*V+2.255e-5*(z*win)+ext.t;
 Pair acc=ext.a+diag*S+(arm/mp)*S*V*V;
 return {V,(tau-h*acc)/(Pair{J,0}-(1/mp)*h*h)};
}
struct Model {
 int N,dim,nr,*ix,cut;
 double g,dt;
 Vec pos,base,field,board;
 Model(double G,int n,int*idx,double*r,double*stat,int c):N(G?3:2),dim(N*D),nr(n),ix(idx),cut(c),g(G),pos(r,r+4*n),base(stat,stat+D),field(P*2),board(P*2){}
 void forces(const double* u,const Ang& q,double t);
 Drive eval(Vec& w,const Ang& q,Vec& a,double t){
   Pair S[7]; double p[7],d[7];
   for(int j=0;j<7;j++){
     int i=port(j);S[j]=sine(q[j].q);
     p[j]=w[i];w[i]-=arm/mp*S[j].a;
     if(g){d[j]=w[i+2*D];w[i+2*D]-=arm/mp*S[j].d;}
   }
   for(int i=0;i<N;i++)spring(a.data()+D*i,w.data()+D*i);
   if(g)forces(w.data(),q,t);
   double *fa=field.data(),*fd=fa+P;
   #pragma omp parallel for simd
   for(int i=0;i<D;i++){
     a[i]=(a[i]+fa[i])/m;
     a[D+i]/=m;
     if(N==3)a[2*D+i]=(a[2*D+i]+fd[i])/m;
   }
   Drive res;
   for(int j=0;j<7;j++){
     int i=port(j);w[i]=p[j];a[i]*=m/mp;
     if(g){w[i+2*D]=d[j];a[i+2*D]*=m/mp;}
     a[i+D]=0;
     res[j]={Pair{a[i],g?a[i+2*D]:0.}-diag*S[j],{fa[D+j],fd[D+j]}};
   }
   return res;
 }
};
#include "field.hpp"
// Start the backward stencil by RK4. This is numerical initialization at t=0,
// using the read equations only, with no external write pulse.
void start(Model& mod, const Ang& y0,const Vec&w0,const Vec&v0,double h,Vec&prev,Vec*a,Drive*l){
 Ang y=y0; Vec w=w0,v=v0,wt(w),vt(v);
 int n=w.size();
 Vec k[4]={Vec(n),Vec(n),Vec(n),Vec(n)};
 for(int step=1;step<=7;step++){
  Ang s=y,r[4];
  for(int m0=0;m0<4;m0++){
   double t=h*(step-1+(m0==0?0:m0==3?1:.5));
   Drive f=mod.eval(m0?wt:w,s,k[m0],t);
   double b=m0==2?h:.5*h;
   for(int j=0;j<7;j++){
     r[m0][j]=rate(j,s[j],f[j]);
     if(m0<3)s[j]=add(y[j],b,r[m0][j]);
   }
   if(m0<3){
    #pragma omp parallel for simd
    for(int i=0;i<n;i++){
     wt[i]=w[i]+b*(m0?vt[i]:v[i]);
     vt[i]=v[i]+b*k[m0][i];
    }
   }
  }
  for(int m0=0;m0<4;m0++)for(int j=0;j<7;j++)y[j]=add(y[j],(m0==0||m0==3)?h/6:h/3,r[m0][j]);
  #pragma omp parallel for simd
  for(int i=0;i<n;i++){
   w[i]+=h*(v[i]+h/6*(k[0][i]+k[1][i]+k[2][i]));
   v[i]+=h/6*(k[0][i]+2*k[1][i]+2*k[2][i]+k[3][i]);
  }
  if(step==1)prev=w;
  l[step]=mod.eval(w,y,a[step],h*step);
 }
}
inline FT interp(const Drive*l,int j,double s){
 FT z{};
 for(int k=0;k<6;k++){
  double c=1;for(int u=0;u<6;u++)if(u!=k)c*=(s+u)/(u-k);
  z.a=z.a+c*l[k][j].a;z.t=z.t+c*l[k][j].t;
 }
 return z;
}
inline Pair hermite(QV x,QV y,double s,double h){
 return ((1-s)*(1-s)*(1+2*s))*x.q+(s*s*(3-2*s))*y.q+(h*s*(1-s)*(1-s))*x.v-(h*s*s*(1-s))*y.v;
}
inline Pair velocity(QV x,QV y,double s,double h){
 return (6*s*(1-s)/h)*(y.q-x.q)+((1-s)*(1-3*s))*x.v+(s*(3*s-2))*y.v;
}
static void step_q(Ang& y,Drive*l,double time,double h,int*counts,double*events,double sub){
 for(int j=0;j<7;j++){
  QV x=y[j];
  int nn=ceil(h/(abs(x.v.a)<.35+110*h?sub:20*sub)-1.e-10);
  double b=h/nn;
  for(int i=0;i<nn;i++){
   auto f1=interp(l,j,double(i)/nn),f2=interp(l,j,(i+.5)/nn),f3=interp(l,j,(i+1.)/nn);
   QV k1=rate(j,x,f1),k2=rate(j,add(x,b/2,k1),f2),k3=rate(j,add(x,b/2,k2),f2),k4=rate(j,add(x,b,k3),f3);
   QV u=add(add(add(add(x,b/6,k1),b/3,k2),b/3,k3),b/6,k4);
   if(x.q.a<0 && u.q.a>=0 && counts[j]<64){
    double s=x.q.a/(x.q.a-u.q.a);
    for(int p=0;p<4;p++)s-=hermite(x,u,s,b).a/(b*velocity(x,u,s,b).a);
    Pair v=velocity(x,u,s,b);
    double dt=hermite(x,u,s,b).d/(v.a+v.d); // A-S
    double *out=events+4*(counts[j]++*7+j);
    out[0]=time+(i+s)*b;out[1]=dt;out[2]=v.a;out[3]=v.d;
   }
   x=u;
  }
  y[j]=x;
 }
}
extern "C" int run(double g,double h,int steps,double sub,int nr,int*ix,double*grid,double*stat,double*initS,double*coeff,double*events,double*energy,int every,int cut){
 Model mod(g,nr,ix,grid,stat,cut);int n=mod.dim;mod.dt=h;
 Vec w(n),prev(n),v(n),a[8];Drive l[8];
 for(auto&z:a)z.resize(n);
 copy(initS,initS+D,w.begin()+D);copy(initS+D,initS+2*D,v.begin()+D);
 Ang y{};int counts[7]={};
 for(int j=0;j<7;j++){y[j].v.a=vstart;v[port(j)]=arm/mp*vstart;}
 double then=omp_get_wtime();
 start(mod,y,w,v,-h,prev,a,l);
 for(int it=0;it<=steps;it++){
   l[0]=mod.eval(w,y,a[0],it*h);
   if(it%every==0){
    double e=0,de=0,dk=0,peak=0,ux=0,dmax=0,work=0;
    #pragma omp parallel for reduction(+:e,de,dk,work) reduction(max:peak,ux,dmax)
    for(int i=D;i<2*D;i++){
     double vel=(w[i]-prev[i])/h, dv=g?(w[i+D]-prev[i+D])/h:0;
     for(int k=0;k<8;k++){vel+=h*coeff[8+k]*a[k][i];if(g)dv+=h*coeff[8+k]*a[k][i+D];}
     e+=.5*m*(vel*vel-w[i]*a[0][i]);peak=max(peak,abs(w[i]));ux=max(ux,abs(w[i-D]));
     if(g){
      de+=m*(dv*vel-w[i+D]*a[0][i]);
      work+=vel*mod.field[P+i-D];
      dk+=.5*m*(dv*dv-w[i+D]*(a[0][i+D]-mod.field[P+i-D]/m));
      dmax=max(dmax,abs(w[i+D]));
     }
    }
    double* o=energy+8*(it/every);o[0]=it*h;o[1]=e;o[2]=de;o[3]=dk;o[4]=peak;o[5]=ux;o[6]=dmax;o[7]=work;
    if((it/every)%10==0) {printf("t=%.3f elapsed %.2f s  ticks=%d,%d E=%.11g dE=%.5g maxU=%.4g q=%.4g\n",it*h,omp_get_wtime()-then,counts[0],counts[6],e,de,peak,y[0].q.a);fflush(stdout);}
   }
   if(it==steps || *min_element(counts,counts+7)==64)break;
   step_q(y,l,it*h,h,counts,events,sub);
   double h2=h*h;
   #pragma omp parallel for simd
   for(int i=0;i<n;i++){
    double s=0;
    for(int k=0;k<8;k++)s+=coeff[k]*a[k][i];
    prev[i]=w[i]+((w[i]-prev[i])+h2*s);
   }
   w.swap(prev);
   for(int k=7;k>0;k--){a[k].swap(a[k-1]);l[k]=l[k-1];}
 }
 return *min_element(counts,counts+7);
}
