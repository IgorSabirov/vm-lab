#include "lift.cpp"
// Independent observation: propagate the nonlinear forced system along a complete clock cycle.
// The shadow here follows yaw variations while using the unperturbed translation.
Extended physical(const Extended& v,double r,double torque){
    auto ret=rates(v,r,torque);
    double phi=v[14],st=std::sin(v[24]),ct=std::cos(v[24]),vel=v[25];
    double ex=.5*std::sin(phi)-.86602540378443865*std::cos(phi);
    double ey=-.5*std::cos(phi)-.86602540378443865*std::sin(phi);
    double sign=std::tanh(vel/.05),z=sign*v[24];
    double gate=.5*(std::tanh((z+.192)/.05)-std::tanh((z-.273)/.05));
    ret[25]=(arm*g*st-d*vel+tau*sign*gate-arm*ct*(ex*ret[6]+ey*ret[7]+r*ret[20]))/I+st*ct*v[20]*v[20];
    return ret;
}
extern "C" void nonlinear(const double* start, const double* delta, double r,double P,int n,
    double f,double strength,double quadrature,double* output) {
    Extended v;
    for(int i=0;i<12;i++){v[i]=start[i];v[i+12]=start[i]+strength*delta[i]*scales[i];}
    v[24]=start[4]+strength*(delta[4]-delta[12])*.7;
    v[25]=start[10]+strength*(delta[10]-delta[13])*8.;
    double dt=P/n;
    auto drive=[&](double t){return torque_unit*strength*std::cos(2*3.141592653589793*f*t+quadrature);};
    for(int j=0;j<n;j++) {
        double t=j*dt;
        output[2*j]=v[16]-v[4]; output[2*j+1]=v[24]-v[4];
        auto a=physical(v,r,drive(t));
        auto b=physical(increment(v,a,dt/2),r,drive(t+dt/2));
        auto h=physical(increment(v,b,dt/2),r,drive(t+dt/2));
        auto e=physical(increment(v,h,dt),r,drive(t+dt));
        for(int i=0;i<26;i++) v[i]+=dt/6*(a[i]+2*b[i]+2*h[i]+e[i]);
    }
}
