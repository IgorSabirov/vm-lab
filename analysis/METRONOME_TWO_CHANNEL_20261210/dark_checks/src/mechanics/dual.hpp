#include "engine/dynamics.cpp"
namespace ad {
struct Dual {
    double x,v;
    Dual(double a=0.,double b=0.): x(a),v(b) {}
    Dual& operator+=(Dual a){ x+=a.x; v+=a.v; return *this; }
    Dual& operator-=(Dual a){ x-=a.x; v-=a.v; return *this; }
};
Dual operator+(Dual a,Dual b){ return {a.x+b.x,a.v+b.v};}
Dual operator-(Dual a,Dual b){ return {a.x-b.x,a.v-b.v};}
Dual operator-(Dual a){return {-a.x,-a.v};}
Dual operator*(Dual a,Dual b){return {a.x*b.x,a.v*b.x+a.x*b.v};}
Dual operator/(Dual a,Dual b){double q=a.x/b.x;return {q,(a.v-q*b.v)/b.x};}
Dual sin(Dual a){return {std::sin(a.x),std::cos(a.x)*a.v};}
Dual cos(Dual a){return {std::cos(a.x),-std::sin(a.x)*a.v};}
Dual tanh(Dual a){double q=std::tanh(a.x);return {q,(1.-q*q)*a.v};}
using DState=std::array<Dual,12>;
#include "differentiated.inc"
DState rates(const DState& y,double r,double f,double torque,double t){
    auto system=assembly(y,r);
    system.force[3]+=torque*std::cos(2*std::acos(-1.)*f*t);
    DState dy;
    std::copy(y.begin()+6,y.end(),dy.begin());
    solve(system,0,dy.data()+6);
    return dy;
}
DState add(const DState& y, const DState& rate,double dt) {
    DState z;
    for(int k=0;k<12;k++) z[k]=y[k]+dt*rate[k];
    return z;
}
}
