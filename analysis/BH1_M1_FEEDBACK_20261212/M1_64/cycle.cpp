#include "dynamics.h"
extern "C" int period(double *W,int length,double t,double v,double alpha,double target,double tau,double noise,double maxstep,double *out){
  double h=length?W[0]:.001;int lo=int(floor(t/h));
  State x{0.,v,alpha,0.,0.,0.};
  Spring f{target,tau,1.,noise};
  int steps=0;
  for(int j=lo;j<lo+int(1.0/h)+1;++j){
    if(length && j+2>=length)return -1;
    double begin=max(0.,t-j*h),dt=h-begin;
    if(dt<1.e-16)continue;
    double u=length?W[j+1]:0.,du=length?W[j+2]-u:0.;
    int m=max(1,int(ceil(dt/min(maxstep*(abs(x.v)<.8?.08:1.),tau*.09))));
    double ds=dt/m;
    for(int k=0;k<m;k++){
      double a=u+du*((begin+k*ds)/h),b=u+du*((begin+(k+1)*ds)/h);
      State y=f.step(x,ds,a,b);++steps;
      if(x.q<0&&y.q>=0){
        double l=0,r=1;
        for(int i=0;i<48;i++){
          double s=.5*(l+r);
          if(f.step(x,s*ds,a,a+s*(b-a)).q<0)l=s;else r=s;
        }
        State z=f.step(x,l*ds,a,a+l*(b-a));
        double span=(j*h-t)+begin+(k+l)*ds;
        out[0]=span;out[1]=z.v;out[2]=z.angle;out[3]=z.work;out[4]=z.load;out[5]=z.heat;
        out[6]=.5*J*(z.v*z.v-v*v);
        out[7]=out[6]-z.work-z.load+z.heat;
        out[8]=.5*(alpha-target)*(alpha-target)*(-expm1(-2*span/tau));
        return steps;
      }
      x=y;
    }
  }
  return -2;
}
