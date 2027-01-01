// M1 at r/R=2 coupled to the canonical l=2 massless scalar of SAdS5.
// Units of field time chosen to equal 1 local second at the port.
#include <algorithm>
#include <cmath>
#include <vector>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <string>
#include <stdexcept>
using namespace std;
const double pi=acos(-1.), D=1.7175358711063665462/2, O=.946483930467438695/2;
const double arm=.0086*.027-.019*.025,J=.0086*.027*.027+.019*.025*.025,
 drag=2.4e-6,grav=9.81,torque=.0000451, init=7.9119288929;
const double G=.01,A=.6,B=.0012,Dr=B*B/(4*A);
double P(double z){return log((z-1)/(z+1))/6+sqrt(2.)*atan(z/sqrt(2.))/3;}
double pot(double x){
 double lo=1,hi=3,goal=P(2)+x;
 while(P(hi)<goal)hi*=2;
 for(int l=0;l<75;++l){double z=(lo+hi)/2; if(P(z)<goal)lo=z;else hi=z;}
 double z=hi,f=1+z*z-2/(z*z),fp=2*z+4/(z*z*z);
 return f*(8/(z*z)+1.5*fp/z+.75*f/(z*z));
}
double sinc(double x){return abs(x)<1.e-10?1.:sin(x)/x;}
double esc(double q,double v){
 double s=tanh(v/.05),z=q*s;
 return torque*s*.5*(tanh((z+.192)/.05)-tanh((z-.273)/.05));
}
double E(double q,double v){return J*v*v/2-arm*grav*(1-cos(q));}
double crossing(double q,double v,double r,double w,double h){
 double a=0,b=1;
 for(int k=0;k<50;k++){
  double t=(a+b)/2;
  double y=(1-t)*(1-t)*((1+2*t)*q+t*h*v)+t*t*((3-2*t)*r+(t-1)*h*w);
  if((y>0)==(q>0))a=t;else b=t;
 }
 return (a+b)/2;
}
int main(int argc,char** argv){
 if(argc!=10){cerr<<"wave out case(A,B,C) N lambda length mode(shot,rec,off,bare) end trace slice\n";return 1;}
 string o=argv[1],setting=argv[2],mode=argv[6];
 int N=stoi(argv[3]),tr=stoi(argv[8]);double lam=stod(argv[4]),L=stod(argv[5]),T=stod(argv[7]),deep=stod(argv[9]);
 bool wall=setting=="B",second=setting=="C",off=mode=="off",bare=mode=="bare",rec=mode=="rec";
 double h=D/N; int n=ceil(T/h),nl=wall?N:ceil(deep/h), nr=lround(O/h),M=nl+nr,r=nl,cut=nl-N;
 // x=-D and x=0 are grid nodes. Endpoints are Dirichlet. No signal can reach the artificial far left during record if deep>T.
 if(!wall && deep<=T)throw runtime_error("causal truncation");
 vector<double> V(M+1,0),iv(M+1),p(M+1),c(M+1),w(M+1);
 for(int i=1;i<M;++i){
  double x=(i-r)*h;
  V[i]=pot(x);
  if(second && i<cut){
   double s=(cut-i)*h;
   if(s<L)V[i]+=lam*pow(sin(pi*s/L),4);
  }
  iv[i]=1/(1+.5*h*h*V[i]);
 }
 auto energy=[&](int i0,int i1){
  long double en=0;
  for(int i=i0;i<i1;i++){
   double a=w[i+1]-c[i],b=w[i]-c[i+1];
   en+=(a*a+b*b)/(4*h)+h/8*(V[i]*(w[i]*w[i]+c[i]*c[i])+V[i+1]*(w[i+1]*w[i+1]+c[i+1]*c[i+1]));
  }
  return double(en);
 };
 ofstream tick(o+".ticks"),signal(o+".signal"),stat(o+".stat");tick<<setprecision(17);stat<<setprecision(17);signal<<setprecision(16);
 tick<<"half,t,v,qfield,work,heat,emitted,field,inside,defect,detector_heat\n";
 signal<<"time,theta,v,field,u,far,ufar,Q,tau_feedback\n";
 double q=0,v=init,vv=v;
 // One inverse half step centers the mechanical state about t=0.
 for(int k=0;k<20;k++){
  double vm=(v+vv)/2,qm=-h*vm/4;
  vv=v-h/2*(arm*grav*sin(qm)*sinc(h*vm/4)-drag*vm+esc(qm,vm))/J;
 }
 q=-h*(v+vv)/4;v=vv;
 double en0=E(q,v),work=0,heat=0,net=0,em=0,det=0,err=0,peak=0,defect=0;
 int half=0;bool latched=false;
 double fi=.2/h;int f0=r+int(floor(fi));double b0=fi-floor(fi);
 for(int step=0;step<=n;step++){
  const double * __restrict__ a=c.data(),* __restrict__ z=p.data(),* __restrict__ b=iv.data();
  double * __restrict__ y=w.data();
  #pragma GCC ivdep
  for(int i=1;i<M;++i)y[i]=(a[i-1]+a[i+1])*b[i]-z[i];
  double freeu=(w[r]-p[r])/(2*h);
  bool emit=half==0;
  double vm=v,qm=q,g=0,gr=0,al=0,d=0,u=0,F=0,ta=0,fb=0,newv=v;
  for(int k=0;k<18;k++){
   qm=q+h*vm/2;
   double s=sin(qm),co=cos(qm);
   double e=emit?0:(latched?1:clamp(-qm/.2,0.,1.));
   e=e*e*(3-2*e);
   al=bare?0:A*e; d=bare?0:Dr*e;
   g=bare?0:(emit?G*s*s:(rec?B*e*co:0));
   gr=bare?0:(emit?g:(off?0:B*e*co));
   u=(freeu+.5*iv[r]*g*vm)/(1+.5*iv[r]*al);
   F=g*vm-al*u;ta=esc(qm,vm);
   fb=-gr*u-d*vm;
   newv=v+h*(arm*grav*s*sinc(h*vm/2)-drag*vm+ta+fb)/J;
   double next=(v+newv)/2;
   if(abs(next-vm)<2.e-15)break;
   if(k==17 && abs(next-vm)>2e-13)throw runtime_error("midpoint not converged");
   vm=next;
  }
  if(!emit && qm<=-.2)latched=true;
  w[r]+=h*iv[r]*F;
  double nq=q+h*vm;
  work+=h*vm*ta;heat+=h*drag*vm*vm;net+=h*u*F;
  if(emit)em+=h*u*F;
  det+=h*(al*u*u+d*vm*vm+(gr-g)*vm*u);
  bool cross=step>0 && ((q<0 && nq>=0)||(q>0 && nq<=0));
  double time=step*h;
  if(tr && time<=T){
   double far=(1-b0)*c[f0]+b0*c[f0+1];
   double uf=((1-b0)*(w[f0]-p[f0])+b0*(w[f0+1]-p[f0+1]))/(2*h);
   signal<<time<<','<<qm<<','<<vm<<','<<c[r]<<','<<u<<','<<far<<','<<uf<<','<<F<<','<<fb<<'\n';
  }
  if(cross||step==n || step%max(1,N/8)==0){
   double energy1=energy(0,cut),full=energy1+energy(cut,M);
   defect=E(nq,newv)-en0+full+det+heat-work;
   err=max(err,abs(defect));peak=max(peak,abs(full-net));
   if(cross){
    double s=crossing(q,v,nq,newv,h);
    double event=time+h*(s-.5);
    double ve=(6*s*(1-s)*(nq-q)/h+(1-4*s+3*s*s)*v+(3*s*s-2*s)*newv);
    half++;
    if(event<=T)tick<<half<<','<<event<<','<<ve<<','<<c[r]<<','<<work<<','<<heat<<','<<em<<','<<full<<','<<energy1<<','<<defect<<','<<det<<'\n';
   }
  }
  v=newv;q=nq;p.swap(c);c.swap(w);
 }
 stat<<h<<' '<<em<<' '<<err<<' '<<peak<<' '<<net<<' '<<det<<' '<<work<<' '<<heat<<' '<<en0<<' '<<nr*h<<' '<<half<<'\n';
}
