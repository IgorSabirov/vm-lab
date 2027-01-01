// Single active M1 pendulum, kinetic cross term h(theta) theta_dot X_dot.
// Bare support represented by its collocated spectral measure, SI units after scaling.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
using Vec=std::vector<double>;
constexpr double arm=.0086*.027-.019*.025, J=.0086*.027*.027+.019*.025*.025;
constexpr double drag=2.4e-6, gravity=9.81, torque=.0000451;
struct Port {
    Vec b,omega2;
    double s=0, m, load, gain;
    // y = angle, angular speed, accumulated escapement work, dissipated heat, q[], u[].
    double rates(const Vec& y,Vec& dy) const {
        size_t l=b.size();
        double theta=y[0],v=y[1],sinth=std::sin(theta),h=arm*std::cos(theta);
        double sign=std::tanh(v/.05), z=theta*sign;
        double gate=.5*(std::tanh((z+.192)/.05)-std::tanh((z-.273)/.05));
        double tau=gain*torque*sign*gate;
        double action=arm*gravity*sinth-drag*v+tau;
        double bare_acc=0;
        for(size_t i=0;i<l;i++) bare_acc-=b[i]*omega2[i]*y[4+i];
        double f0=arm*sinth*v*v-h*action/J;
        double imp=load-h*h/J;
        double acc=(bare_acc+s/m*f0)/(1+s/m*imp);
        double force=f0-imp*acc;
        dy[0]=v; dy[1]=(action-h*acc)/J; dy[2]=tau*v; dy[3]=drag*v*v;
        for(size_t i=0;i<l;i++){
            dy[4+i]=y[4+l+i];
            dy[4+l+i]=-omega2[i]*y[4+i]+b[i]*force/m;
        }
        return acc;
    }
    double energy(const Vec& y) const {
        size_t l=b.size();double vport=0,es=0;
        for(size_t i=0;i<l;i++){
            double q=y[4+i],u=y[4+l+i]; vport+=b[i]*u;
            es+=.5*m*(u*u+omega2[i]*q*q);
        }
        return .5*J*y[1]*y[1]-arm*gravity*(1-std::cos(y[0]))+
               es+.5*load*vport*vport+arm*std::cos(y[0])*vport*y[1];
    }
};
double root_fraction(double q0,double v0,double q1,double v1,double dt){
    double a=0,b=1;
    for(int j=0;j<42;j++){
        double u=(a+b)/2,u2=u*u,u3=u2*u;
        double q=(2*u3-3*u2+1)*q0+(u3-2*u2+u)*dt*v0+
                 (-2*u3+3*u2)*q1+(u3-u2)*dt*v1;
        if((q>0)==(q0>0)) a=u; else b=u;
    }
    return (a+b)/2;
}
int main(int argc,char** argv){
    if(argc!=11){std::cerr<<"measure mode dt ts mass load gain start_speed trace endtime\n";return 1;}
    std::string name=argv[1], mode=argv[2], trace=argv[9];
    double dt=std::stod(argv[3]),ts=std::stod(argv[4]);
    Port p; p.m=std::stod(argv[5]);p.load=std::stod(argv[6]);p.gain=std::stod(argv[7]);
    if(name!="-"){
        std::ifstream in(name); if(!in)return 2;
        std::string line;std::getline(in,line);
        while(std::getline(in,line)){
            std::replace(line.begin(),line.end(),',',' ');std::istringstream row(line);
            double lam,w;if(!(row>>lam>>w)||w<0)return 3;
            p.b.push_back(std::sqrt(w));p.omega2.push_back(lam/(ts*ts));p.s+=w;
        }
    }
    if(mode=="matched" || mode=="prompt"){
        double w=std::max(0.,1.-p.s);
        p.b.push_back(std::sqrt(w));p.omega2.push_back(0.);p.s+=w;
    }
    size_t n=4+2*p.b.size(); Vec y(n),tmp(n),k1(n),k2(n),k3(n),k4(n);
    y[1]=std::stod(argv[8]);
    double E0=p.energy(y),err=0;std::vector<double> events;std::ofstream log;
    if(trace!="-"){log.open(trace); log<<"time_s,angle,speed,port_accel,esc_work_J,heat_J\n"<<std::setprecision(16);}
    int stride=std::max(1,int(std::round(.0005/dt))), steps=int(std::ceil(std::stod(argv[10])/dt));
    for(int t=0;t<steps;t++){
        double q0=y[0],v0=y[1]; double acc=p.rates(y,k1);
        if(t%stride==0){
            err=std::max(err,std::abs(p.energy(y)-E0-y[2]+y[3]));
            if(log.is_open())log<<t*dt<<','<<q0<<','<<v0<<','<<acc<<','<<y[2]<<','<<y[3]<<'\n';
        }
        for(size_t i=0;i<n;i++)tmp[i]=y[i]+dt*k1[i]/2;
        p.rates(tmp,k2);
        for(size_t i=0;i<n;i++)tmp[i]=y[i]+dt*k2[i]/2;
        p.rates(tmp,k3);
        for(size_t i=0;i<n;i++)tmp[i]=y[i]+dt*k3[i];
        p.rates(tmp,k4);
        for(size_t i=0;i<n;i++)y[i]+=dt*(k1[i]+2*k2[i]+2*k3[i]+k4[i])/6;
        if(q0*y[0]<0)events.push_back((t+root_fraction(q0,v0,y[0],y[1],dt))*dt);
    }
    if(events.size()<2)return 4;
    std::cout<<std::setprecision(17); for(double v:events)std::cout<<v<<' '; std::cout<<'\n';
}
