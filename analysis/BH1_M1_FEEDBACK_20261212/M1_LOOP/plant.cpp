// Causal continuations. A reader takes only the current speed and the two positions of the memory wheels.
#include <iostream>
#include <iomanip>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
#include <stdexcept>
using namespace std;
const double J=.019*.025*.025+.0086*.027*.027;
const double G=.0002428*9.81;
struct State{
 double q,v,angle,work,load,heat;
 State operator+(State y)const{return {q+y.q,v+y.v,angle+y.angle,work+y.work,load+y.load,heat+y.heat};}
 State operator*(double a)const{return {q*a,v*a,angle*a,work*a,load*a,heat*a};}
};
struct Spring {
 double target,tau,feedback;
 State rhs(State x,double incoming) const {
  double s=tanh(20*x.v),p=x.q*s-x.angle;
  double escapement=2.255e-5*s*(tanh(20*p+3.84)-tanh(20*p-5.46));
  double drive=-.0012*cos(x.q)*(incoming/1.3)*feedback;
  return {x.v,(drive+escapement-3e-6*x.v-G*sin(x.q))/J,(target-x.angle)/tau,
          x.v*escapement,x.v*drive,3e-6*x.v*x.v};
 }
 State step(State x,double dt,double w0,double w1)const{
  double wm=.5*(w0+w1);
  State k1=rhs(x,w0), k2=rhs(x+k1*(dt*.5),wm), k3=rhs(x+k2*(dt*.5),wm),k4=rhs(x+k3*dt,w1);
  return x+(k1+k2*2+k3*2+k4)*(dt/6);
 }
};
struct Banks{
 double axis1,axis3;
 void write(int n,double v){if(n==1)axis1=v/8.; if(n==3)axis3=v/8.;}
 double residual(double v) const {
  double r3=pow(axis3/axis1,2),r6=pow((v/8.)/axis1,2);
  return (.94250965-r6)+2.2521081932179547*(r3-.97797416587227193);
 }
};
struct History{
 double h,t6,v6;int index;vector<double> in; Banks bank;
 History(string path){
  ifstream f(path+".events");int n; double t,v;
  while(f>>n>>t>>v){bank.write(n,v);if(n==6){t6=t;v6=v;}}
  ifstream g(path+".incident");g>>h>>index;
  while(g>>v)in.push_back(v);
  if(in.size()<3)throw runtime_error("input");
 }
};
int main(int argc,char**argv){
 if(argc!=2)return 2;
 string path=argv[1];
 History F(path+"A");
 vector<History>S;
 for(string tag:{"A","C","I","Z"})S.emplace_back(path+tag);
 string op; int field,memory,clamp,refine,trace;
 double amplitude,tau,feedback;
 cout<<setprecision(17);
 while(cin>>op>>field>>memory>>clamp>>amplitude>>tau>>feedback>>refine>>trace){
  const auto &H=S.at(field);
  double v=clamp?F.v6:H.v6;
  // Independent intervention: the wheels are transferred before the comparator is evaluated.
  Banks bank=S.at(memory).bank;
  double D=bank.residual(v);int bit=D>0;
  double threshold=.94250965;
  if(op=="weak")threshold-=.5*D;
  double target=(op=="weak"||op=="off")?0.:(1-2*bit)*amplitude*.001;
  bank={0.,0.}; // release the sample wheels, retain only the latch
  Spring escapement{target,tau,feedback};
  State x{0.,v,0.,0.,0.,0.};
  double initial=.5*J*v*v,span=0;
  bool done=false;
  for(size_t j=0;j+1<H.in.size() && !done;j++){
   double t0=H.h*(H.index+j)-H.t6;
   double f0=j==0?std::clamp(-t0/H.h,0.,1.):0.,dt=H.h*(1.-f0);
   double dl=H.in[j+1]-H.in[j];
   int m=max(1,int(ceil(dt/(abs(x.v)<.8?6.e-6:7.e-5)*refine)));
   double ds=dt/m;
   for(int k=0;k<m;++k){
    double w0=H.in[j]+dl*(f0+(1.-f0)*k/m),w1=H.in[j]+dl*(f0+(1.-f0)*(k+1)/m);
    State y=escapement.step(x,ds,w0,w1);
    if(x.q<0 && y.q>=0){
     double l=0,r=1;
     for(int i=0;i<50;++i){
      double u=(l+r)*.5;
      if(escapement.step(x,u*ds,w0,w0+u*(w1-w0)).q<0)l=u;else r=u;
     }
     x=escapement.step(x,l*ds,w0,w0+l*(w1-w0));span=t0+H.h*f0+(k+l)*ds;
     double err=.5*J*x.v*x.v+G*(1-cos(x.q))-initial-x.work-x.load+x.heat;
     cout<<D<<" "<<bit<<" "<<threshold<<" "<<target<<" "<<v<<" "<<span<<" "<<x.v<<" "<<x.angle<<" "<<x.work<<" "<<x.load<<" "<<x.heat<<" "<<err<<"\n";
     escapement.target=0; // event 7 releases the anchor, angle continuous
     done=true;break;
    }
    x=y;
   }
  }
  if(!done)throw runtime_error("tick 7 not found");
  cout.flush();
 }
}
