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
 double target,tau,feedback,jitter;
 State rhs(State x,double incoming) const {
  double s=tanh(20*x.v),p=x.q*s-x.angle-jitter;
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
