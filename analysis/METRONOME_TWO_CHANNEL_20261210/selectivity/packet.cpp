#include "engine/dynamics.cpp"
#ifndef PULSE_MASK
#define PULSE_MASK 0
#endif
// Local sinusoidal torque in micro-newton metres. The autonomous equations are unmodified.
State drive_rate(const State& y,double r,double torque) {
    auto system=assembly(y,r);
    system.force[3]+=1.e-6*torque;
    State result;
    std::copy_n(y.begin()+6,6,result.begin());
    solve(system,PULSE_MASK,result.data()+6);
    return result;
}
extern "C" void packet(double* state,double r,double P,int cycles,int sub,
                       double frequency,double strength,double phase) {
    State y;
    std::copy_n(state,12,y.begin());
    const double dt=P/sub, w=2*3.14159265358979323846*frequency;
    for(int j=0;j<cycles*sub;j++){
        double t=j*dt;
        auto a=drive_rate(y,r,strength*std::cos(w*t+phase));
        double half=strength*std::cos(w*(t+dt/2)+phase);
        auto b=drive_rate(shift(y,a,dt/2),r,half);
        auto c1=drive_rate(shift(y,b,dt/2),r,half);
        auto d1=drive_rate(shift(y,c1,dt),r,strength*std::cos(w*(t+dt)+phase));
        for(int i=0;i<12;i++) y[i]+=dt*(a[i]+2*b[i]+2*c1[i]+d1[i])/6;
    }
    std::copy_n(y.begin(),12,state);
}
