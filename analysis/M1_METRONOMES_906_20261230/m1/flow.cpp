// Independent differential of the 8 coupled mass equations. Rows: x,q[7],u,v[7].
// Column zero is the nonlinear state. Other columns transport first variations.
#include <algorithm>
#include <array>
#include <cmath>
using namespace std;
constexpr double J=1.81444e-5,b=-.0002428,cm=2.4e-6,tau=4.51e-5, cb=1.2232*.047;
struct P {double M,k,d;};
template<int N> struct Y { double a[16][N]; };
template<int N> inline void rhs(const Y<N>&y,Y<N>&f,P p){
 double den=p.M,force=-p.k*y.a[0][0]-cb*y.a[8][0];
 double h[8],s[8],l[8],lq[8],lv[8];
 for(int i=0;i<8;i++)for(int j=0;j<N;j++)f.a[i][j]=y.a[i+8][j];
 for(int i=1;i<8;i++){
   double q=y.a[i][0],v=y.a[i+8][0],r=i==1?1.0:(i<=4?1+p.d:1-p.d);
   h[i]=b*cos(q);s[i]=b*sin(q);
   double z=tanh(20*v),a=tanh(20*(q*z+.192)),e=tanh(20*(q*z-.273));
   double gate=.5*(a-e),der=10*(e*e-a*a);
   l[i]=(9.81*r*r*s[i]+tau*z*gate-cm*v)/J;
   lq[i]=(9.81*r*r*h[i]+tau*z*z*der)/J;
   lv[i]=(tau*20*(1-z*z)*(gate+q*z*der)-cm)/J;
   den-=h[i]*h[i]/J;
   force+=s[i]*v*v-h[i]*l[i];
 }
 double acc=force/den;
 f.a[8][0]=acc;
 for(int i=1;i<8;i++)f.a[i+8][0]=l[i]-h[i]*acc/J;
 if constexpr(N>1){
   for(int j=1;j<N;j++)f.a[8][j]=-p.k*y.a[0][j]-cb*y.a[8][j];
   for(int i=1;i<8;i++){
     double v=y.a[i+8][0],A=lq[i]+s[i]*acc/J,B=lv[i];
     double C=h[i]*v*v+s[i]*f.a[i+8][0]-h[i]*A,D=2*s[i]*v-h[i]*B;
     for(int j=1;j<N;j++){
       f.a[i+8][j]=A*y.a[i][j]+B*y.a[i+8][j];
       f.a[8][j]+=C*y.a[i][j]+D*y.a[i+8][j];
     }
   }
   for(int j=1;j<N;j++) f.a[8][j]/=den;
   for(int i=1;i<8;i++) for(int j=1;j<N;j++) f.a[i+8][j]-=h[i]/J*f.a[8][j];
 }
}
template<int N> inline void add(const Y<N>&y,const Y<N>&k,Y<N>&z,double dt){
 for(int i=0;i<16;i++) for(int j=0;j<N;j++)z.a[i][j]=y.a[i][j]+dt*k.a[i][j];}
template<int N> inline void step(const Y<N>&y,Y<N>&z,double dt,P p){
 Y<N> e,a,f,g,h;
 rhs(y,a,p);add(y,a,e,dt*.5);rhs(e,f,p);add(y,f,e,dt*.5);rhs(e,g,p);add(y,g,e,dt);rhs(e,h,p);
 for(int i=0;i<16;i++)for(int j=0;j<N;j++)
 z.a[i][j]=y.a[i][j]+(dt/6)*(a.a[i][j]+h.a[i][j]+2*(f.a[i][j]+g.a[i][j]));
}
template<int N> inline double hs(const Y<N>&x,double dt){double v=1.;for(int i=9;i<16;i++)v=min(v,abs(x.a[i][0]));return v<.65?dt/12:dt;}
extern "C" double section(double *state,double M,double k,double d,double dt,double *out){
 Y<16> y={},z,f; P p{M,k,d};
 for(int i=0;i<16;i++){y.a[i][0]=state[i];if(i!=1)y.a[i][i==0?1:i]=1.;}
 double t=0;
 while(t<3.){
   double h=hs(y,dt);step(y,z,h,p);
   if(y.a[1][0]<0 && z.a[1][0]>=0){
      double r=h*(-y.a[1][0])/(z.a[1][0]-y.a[1][0]);
      for(int a=0;a<4;a++){step(y,z,r,p);if(abs(z.a[1][0])<1.e-15)break;r-=z.a[1][0]/z.a[9][0];}
      rhs(z,f,p);
      for(int i=0;i<16;i++){
        out[16*i]=z.a[i][0];
        for(int j=1;j<16;j++)out[16*i+j]=z.a[i][j]-f.a[i][0]*z.a[1][j]/z.a[9][0];
      }
      out[16]=0;
      return t+r;
   }
   t+=h;y=z;
 }
 return -1;
}
extern "C" void timegrid(double*init,double M,double k,double d,double dt,double interval,int n,double *out){
 Y<1> y,z;P p{M,k,d};
 for(int i=0;i<16;i++)y.a[i][0]=init[i];
 double t=0;
 for(int j=0;j<=n;j++){
    const double goal=j*interval;
    while(t<goal){
       double h=min(goal-t,hs(y,dt));step(y,z,h,p);y=z;t+=h;
    }
    for(int i=0;i<16;i++)out[16*j+i]=y.a[i][0];
 }
}
