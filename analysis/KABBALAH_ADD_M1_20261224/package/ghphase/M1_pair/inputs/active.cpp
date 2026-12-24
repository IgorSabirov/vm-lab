// Seven identical, parallel, active pendula on a translating board.
// State order: X, t, A1,A2,A3, B1,B2,B3 followed by the eight velocities.
#include <algorithm>
#include <array>
#include <cmath>

using State=std::array<double,16>;
constexpr double grav=9.81, arm=.0086*.027-.019*.025;
constexpr double inertia=.0086*.027*.027+.019*.025*.025, mass=.12+7*(.13+.019+.0086);
constexpr double k=mass*grav/.35, c=mass*.047, drag=2.4e-6, torque=.0000451;

State rates(const State& y,double delta){
    State dy{};
    std::copy_n(y.begin()+8,8,dy.begin());
    double force=-k*y[0]-c*y[8], schur=mass;
    std::array<double,8> cross{},local{};
    for(int i=1;i<8;i++){
        const double theta=y[i], v=y[8+i], s=std::sin(theta);
        const double sign=std::tanh(v/.05), z=theta*sign;
        const double gate=.5*(std::tanh((z+.192)/.05)-std::tanh((z-.273)/.05));
        cross[i]=arm*std::cos(theta);
        const double factor=i==1?1.:(i<5?1.+delta:1.-delta);
        local[i]=arm*grav*s*factor*factor-drag*v+torque*sign*gate;
        force+=arm*s*v*v-cross[i]*local[i]/inertia;
        schur-=cross[i]*cross[i]/inertia;
    }
    dy[8]=force/schur;
    for(int i=1;i<8;i++)dy[8+i]=(local[i]-cross[i]*dy[8])/inertia;
    return dy;
}
State shift(State y,const State& v,double h){
    for(int i=0;i<16;i++)y[i]+=h*v[i];
    return y;
}
extern "C" void trajectory(const double* initial,double T,int grid,int stride,double delta,double* output){
    State y;std::copy_n(initial,16,y.begin());
    const double h=T/grid;
    std::copy_n(y.begin(),16,output);
    for(int i=1;i<=grid;i++){
        auto a=rates(y,delta),b=rates(shift(y,a,h/2),delta);
        auto c1=rates(shift(y,b,h/2),delta),d=rates(shift(y,c1,h),delta);
        for(int j=0;j<16;j++)y[j]+=h/6*(a[j]+2*b[j]+2*c1[j]+d[j]);
        if(i%stride==0)std::copy_n(y.begin(),16,output+16*(i/stride));
    }
}
