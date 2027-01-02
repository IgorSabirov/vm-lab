#include "dual.hpp"
namespace {
using namespace ad;
struct S { DState y; std::array<double,12> integral{}; };
S rate(const S& u,double r,double w,double t,double phase){
    S v;
    auto sys=ad::assembly(u.y,r);
    sys.force[3]+=Dual(0,1e-6*std::cos(w*t+phase));
    std::copy(u.y.begin()+6,u.y.end(),v.y.begin());
    ad::solve(sys,0,v.y.data()+6);
    for(int i=0;i<6;i++){
        v.integral[2*i]=u.y[i].v*std::cos(w*t);
        v.integral[2*i+1]=-u.y[i].v*std::sin(w*t);
    }
    return v;
}
S step(const S& u,const S& v,double dt){
    S a;
    for(int i=0;i<12;i++){a.y[i]=u.y[i]+dt*v.y[i];a.integral[i]=u.integral[i]+dt*v.integral[i];}
    return a;
}
}
extern "C" void harmonic(const double* initial,const double* variation,double radius,double T,double f,
                            double phase,int grid,double* end,double* out){
    S u;for(int i=0;i<12;i++) u.y[i]=ad::Dual(initial[i],variation[i]);
    double w=2*std::acos(-1.)*f;
    for(int j=0;j<grid;j++){
        int sub=std::min({std::abs(u.y[9].x),std::abs(u.y[10].x),std::abs(u.y[11].x)})<.32?16:1;
        double dt=T/(grid*sub);
        for(int l=0;l<sub;l++){
            double t=(j+double(l)/sub)*T/grid;
            auto a=rate(u,radius,w,t,phase),b=rate(step(u,a,dt/2),radius,w,t+dt/2,phase);
            auto c=rate(step(u,b,dt/2),radius,w,t+dt/2,phase),d=rate(step(u,c,dt),radius,w,t+dt,phase);
            for(int i=0;i<12;i++){
                u.y[i]+=dt/6*(a.y[i]+2*b.y[i]+2*c.y[i]+d.y[i]);
                u.integral[i]+=dt/6*(a.integral[i]+2*b.integral[i]+2*c.integral[i]+d.integral[i]);
            }
        }
    }
    for(int i=0;i<12;i++){end[i]=u.y[i].v;out[i]=u.integral[i]/T;}
}
