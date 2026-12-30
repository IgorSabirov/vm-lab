// Alternative time-domain thermal integration using the eighth-order DOP853 formula.
// The 12-stage fixed-step tableau is provided directly from scipy.integrate.DOP853.
#include <array>
#include <cmath>
#include <algorithm>
using namespace std;
using V=array<double,3>;
constexpr double pi=3.141592653589793,g=pi*pi/15;
struct Model{
 double t0,T0,H0,xmax,ds;
 const double *coef,*A,*B,*C;
 int nfev=0;
 V fun(double s,const V &y,const V &par){
    ++nfev;
    double x=y[0],u=y[1],v=y[2],z=v-u;
    int j=clamp(int(x*4095/xmax),0,4094);
    double dx=x-j*(xmax/4095),c[5];
    for (int k=0;k<5;k++){
        const double*p=coef+5*j+k;
        constexpr int n=4095*5;
        c[k]=((p[0]*dx+p[n])*dx+p[2*n])*dx+p[3*n];
    }
    double T=T0*exp(-x),rt=exp(4*z),rn=(7*pi*pi/40)*rt;
    double rd=g*(par[0]*exp(-4*u)+par[1]*exp(x-3*u)+par[2]*exp(4*x));
    double H=H0*T*T*sqrt(c[0]+rn+rd);
    double Q=-T*T*T*T*T*(c[3]*expm1(9*z)+c[4]*rt*expm1(z));
    double dt_ds=t0*exp(s),dx_dt=(3*H*c[1]+Q)/c[2];
    return {dx_dt*dt_ds,(H-dx_dt)*dt_ds,Q*dt_ds/(4*rn)};
 }
 V advance(double s,double h,const V &y,const V&par){
    V k[12],r=y;
    for(int i=0;i<12;i++){
        V v=y;
        for(int j=0;j<i;j++)for(int m=0;m<3;m++)v[m]+=A[12*i+j]*h*k[j][m];
        k[i]=fun(s+C[i]*h,v,par);
        for(int m=0;m<3;m++)r[m]+=B[i]*h*k[i][m];
    }
    return r;
 }
 V shoot(double tend,const V&par){
    int n=ceil(tend/ds);
    double h=tend/n;V y{};
    for(int j=0;j<n;j++)y=advance(j*h,h,y,par);
    return y;
 }
};
extern "C" int run(double t0,double T0,double H0,double xmax,double ds,const double *coef,const double *AA,const double *BB,const double *CC,
 int donor,int count,const double*ages,const double*w,int ntemp,const double *temps,double *out,double *samples){
 Model m{t0,T0,H0,xmax,ds,coef,AA,BB,CC};
 double tot=0;
 for(int j=0;j<count;j++)tot+=w[j];
 double rc=.75*.2928/1.175*tot;
 double xs=0,us=0,err=0;int iterations=0;
 V pars{};
 if(donor){
    double sb=log(ages[0]/t0);
    xs=sb/2;us=.23;
    while(++iterations<24){
       pars={(rc+.75*tot)*exp(4*us),0,.25*tot*exp(-4*xs)};
       V terminal=m.shoot(sb,pars);
       err=max(abs(terminal[0]-xs),abs(terminal[1]-us));
       if(err<2e-13)break;
       xs=terminal[0];us=terminal[1];
    }
    if(err>=2e-13)return -1;
 }
 double start=0,hot=0,cold=0;int sample=0;
 V y{};
 for(int a=0;a<=count;a++){
    bool last=(a==count);
    double stop=log((last?2e5:ages[a])/t0);
    int n=ceil((stop-start)/ds);
    if(n<=0)return -2;
    double h=(stop-start)/n;
    for(int k=0;k<n;k++){
       double s=start+k*h;
       V b=m.advance(s,h,y,pars);
       if(!(b[0]>y[0]))return -3;
       while(sample<ntemp && b[0]>=temps[sample]){
          double lo=0,hi=h;
          for(int l=0;l<45;l++){
             double z=(lo+hi)/2;
             if(m.advance(s,z,y,pars)[0]<temps[sample])lo=z;else hi=z;
          }
          V p=m.advance(s,hi,y,pars);
          samples[3*sample]=t0*exp(s+hi);samples[3*sample+1]=p[1];samples[3*sample+2]=p[2];
          if(++sample==ntemp){
             if(!last||abs(pars[1])>1e-12)return -4;
             out[0]=xs;out[1]=us;out[2]=err;out[3]=hot;out[4]=cold;
             out[5]=pars[0]*exp(-4*p[1]);out[6]=m.nfev;out[7]=iterations;
             return 0;
          }
       }
       y=b;
    }
    if(last)break;
    if(w[a]>0){cold=1.e3*T0*exp(-y[0]);if(!hot)hot=cold;}
    if(donor){
       if(!a)pars={rc*exp(4*us),tot*exp(3*us-xs),0};
       pars[0]+=w[a]*exp(y[0]+y[1]+3*us-xs);
       pars[1]-=w[a]*exp(3*us-xs);
    }else pars[0]+=w[a]*exp(4*y[1]);
    if(a==count-1)pars[1]=0;
    start=stop;
 }
 return -5;
}
