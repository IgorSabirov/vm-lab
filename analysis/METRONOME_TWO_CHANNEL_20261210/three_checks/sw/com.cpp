#include <quadmath.h>
#include <array>
#include <cstring>
#include <algorithm>
#include <cmath>
#include "quad.inc"
using R=__float128;
R X(const State&y){
 R moment=0;
 for(int i=0;i<3;i++){
   R a=y[2]+i*2*acosq(-R(1))/3;
   moment+=mass*R(.07)*cosq(a)-arm*sinq(y[i+3])*sinq(a);
 }
 return y[0]+moment/total;
}
State rates(const State&y,bool free){
 auto a=assembly(y,.070);
 if(free){for(int j=0;j<2;j++)a.force[j]+=k*y[j]+c*y[6+j];}
 State rhs;std::copy(y.begin()+6,y.end(),rhs.begin());solve(a,0,rhs.data()+6);return rhs;
}
State evolve(State y,R delay,int n,bool free){
 R dt=delay/n;
 for(int i=0;i<n;i++){auto a=rates(y,free),b=rates(shift(y,a,dt/2),free),c=rates(shift(y,b,dt/2),free),d=rates(shift(y,c,dt),free);
 for(int j=0;j<12;j++)y[j]+=dt/6*(a[j]+2*b[j]+2*c[j]+d[j]);}
 return y;
}
extern "C" void widths(const double* initial,double he,double delay,int n,int chirp,int release,double*out){
 State y;std::copy(initial,initial+12,y.begin());R t=delay;
 R sx=sqrtq(R(he)*t/(2*total)),ind=R(he)/(2*total*sx);
 auto end=evolve(y,t,n,release);
 R z0=0,z1=0,x0sq=0,x1sq=0;
 for(int j=0;j<4;j++){
  R a=j==0?sqrtq(R(2)):j==1?-sqrtq(R(2)):0;
  R b=j==2?sqrtq(R(2)):j==3?-sqrtq(R(2)):0;
  State q=y;q[0]+=a*sx;q[6]+=ind*b-chirp*a*sx/t;
  R x0=X(q)-X(y),x1=X(evolve(q,t,n,release))-X(end);
  z0+=x0/4;z1+=x1/4;x0sq+=x0*x0/4;x1sq+=x1*x1/4;
 }
 out[0]=double(sqrtq(x0sq-z0*z0));out[1]=double(sqrtq(x1sq-z1*z1));
 out[2]=double(2*total*sqrtq((x0sq-z0*z0)*(x1sq-z1*z1))/(R(he)*t));
}
