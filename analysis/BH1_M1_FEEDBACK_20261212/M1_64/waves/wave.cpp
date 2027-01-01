double window=0;
// Independent propagation: exponential nodal factor, RK4 M1 subcycling near turns, linear interpolation of incident drive.
#include <cmath>
#include <algorithm>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <vector>
using namespace std;
double phi(double z){return log1p(-2/(z+1))/6+sqrt(2.)*atan(z/sqrt(2.))/3;}
double radius(double x){
 double lo=1,hi=1e6;
 for(int j=0;j<84;j++){
  double m=(lo+hi)*.5;
  if(phi(m)-phi(2)<x)lo=m;else hi=m;
 }
 return (hi+lo)/2;
}
struct X{double q,v; X operator+(X r)const{return {q+r.q,v+r.v};} X operator*(double a)const{return {q*a,v*a};}};
const double inertia=.019*pow(.025,2)+.0086*pow(.027,2);
struct F{double u,source,torque;};
bool rec=false;
F force(X m,int phase,double wave){
 double r=phase==0?0:(phase>1?1:min(1.,max(0.,-m.q*5)));
 double p=r*r*(3-2*r);
 double b=phase==0?.01*pow(sin(m.q),2):.0012*p*cos(m.q);
 double inj=(phase==0||rec)?b*m.v:0;
 double u=(wave+.5*inj)/(1+.3*p);
 return {u,inj-.6*p*u,-b*u-6e-7*p*m.v};
}
X dotx(X m,int phase,double incoming){
 double z=tanh(20*m.v),v=z*m.q-window;
 double M=2.255e-5*z*(tanh(20*v+3.84)-tanh(20*v-5.46));
 return {m.v,(force(m,phase,incoming).torque+M-2.4e-6*m.v-.0002428*9.81*sin(m.q))/inertia};
}
X move(X x,int phase,double dt,double w0,double w1){
 int n=ceil(dt/(abs(x.v)<.7?8e-6:8e-5));
 double h=dt/n;
 for(int i=0;i<n;i++){
  double a=w0+(w1-w0)*i/n,b=w0+(w1-w0)*(i+1)/n;
  X f=dotx(x,phase,a),g=dotx(x+f*(h/2),phase,(a+b)/2);
  X k=dotx(x+g*(h/2),phase,(a+b)/2),l=dotx(x+k*h,phase,b);
  x=x+(f+g*2+k*2+l)*(h/6);
 }
 return x;
}

#include <stdexcept>
int main(int argc,char**argv){
 if(argc!=8)return 2;
 string path=argv[1];int N=atoi(argv[2]);double lam=atof(argv[3]),d=atof(argv[4]);double shift=atof(argv[5]);window=shift;
 const double h=(phi(2)-phi(1.01))/N,T=atof(argv[7]),L=.6;
 int j0=ceil(atof(argv[6])/h), j1=j0+int(floor(.94648393046743869/(2*h)));
 vector<double>a(j1+1),b(j1+1),c(j1+1),w(j1+1),w0(j1+1);
 for(int j=1;j<j1;j++){
  double z=radius((j-j0)*h);
  double f=(z-1)*(z+1)*(1+2/(z*z));
  double v=f*(15./4+35./(4*z*z)+4.5/pow(z,4));
  w0[j]=exp(-.5*h*h*v);
  double y=(j0-N-j)*h;
  if(y>0 && y<L)v+=lam*pow(sin(M_PI*y/L),4);
  w[j]=exp(-.5*h*h*v);
 }
 ofstream ts(path+".events"),signal(path+".incident",ios::binary);signal.write((char*)&h,sizeof(h));
 ts<<setprecision(17);signal<<setprecision(17);
 X x{0,7.9119288929*(1+d)};int phase=0,tick=0;double prev=0;
 for(int n=0;n*h<=T;n++){
  int jmin=max(1,j0-n-1);c[0]=b[1];
  for(int j=jmin;j<j1;j++)c[j]=w[j]*(b[j-1]+b[j+1])-a[j];
  double wave=(c[j0]-a[j0])/(2*h);
  if(n && tick<6){
   X y=move(x,phase,h,prev,wave);
   if(x.q<0&&y.q>=0){
    double l=0,r=1;
    for(int k=0;k<44;k++){
     double s=(l+r)/2;
     if(move(x,phase,h*s,prev,prev+s*(wave-prev)).q>0)r=s;else l=s;
    }
    double v=move(x,phase,h*l,prev,prev+l*(wave-prev)).v;
    ts<<++tick<<" "<<h*(n-1+l)<<" "<<v<<"\n";
    window=0;
   }
   x=y;
   if(!phase && x.q<0)phase=1;
   if(phase==1&&x.q<=-.2)phase=2;
  }
  signal.write((char*)&wave,sizeof(wave));
  c[j0]+=h*force(x,phase,wave).source;
  prev=wave; a.swap(b);b.swap(c);
 }
 return tick==6?0:3;
}
