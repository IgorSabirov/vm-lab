#include "src/dynamics.cpp"
// Each unforced coordinate is a readout. No detector reaction force is present.
using Channels=std::array<long double,10>;
long double mechanical_energy(const State& y,double radius){
    auto sys=assembly(y,radius);
    long double E=.5L*k*(y[0]*y[0]+y[1]*y[1]+rho2*y[2]*y[2]);
    for(int i=0;i<6;i++)for(int j=0;j<6;j++)E+=.5L*sys.m[i][j]*y[6+i]*y[6+j];
    for(int j=3;j<6;j++)E+=arm*g*(std::cos(y[j])-1);
    return E;
}
struct Rate {State dy;Channels p;};
Rate rhs(const State&y,double radius,double drive){
    Rate a{};auto mat=assembly(y,radius);
    mat.force[3]+=drive;std::copy_n(y.begin()+6,6,a.dy.begin());solve(mat,0,a.dy.data()+6);
    a.p[0]=drive*y[9];
    for(int j=0;j<3;j++){
        double v=y[9+j],s=std::tanh(v/.05),z=s*y[3+j];
        double gate=.5*(std::tanh((z+.192)/.05)-std::tanh((z-.273)/.05));
        a.p[1+j]=tau*s*gate*v;
        a.p[4+j]=c*(j==2?rho2:1)*y[6+j]*y[6+j];
        a.p[7+j]=d*v*v;
    }
    return a;
}
extern "C" void budget(const double* init,double radius,double T,double f,double phase,double amp,int grid,int cycles,long double* out){
    State y;std::copy_n(init,12,y.begin());Channels sums{};
    long double E0=mechanical_energy(y,radius);
    const double dt=T/grid,w=2*std::acos(-1.)*f;
    for(int n=1;n<=grid*cycles;n++){
        double t=(n-1)*dt;double a=amp*std::cos(w*t+phase),mid=amp*std::cos(w*(t+dt/2)+phase),b=amp*std::cos(w*(t+dt)+phase);
        auto k1=rhs(y,radius,a),k2=rhs(shift(y,k1.dy,dt/2),radius,mid);
        auto k3=rhs(shift(y,k2.dy,dt/2),radius,mid),k4=rhs(shift(y,k3.dy,dt),radius,b);
        for(int j=0;j<12;j++)y[j]+=dt/6*(k1.dy[j]+2*k2.dy[j]+2*k3.dy[j]+k4.dy[j]);
        for(int j=0;j<10;j++)sums[j]+=dt/6*(k1.p[j]+2*k2.p[j]+2*k3.p[j]+k4.p[j]);
        if(n%grid==0){
            long double* row=out+11*(n/grid-1);
            row[0]=mechanical_energy(y,radius)-E0;std::copy(sums.begin(),sums.end(),row+1);
        }
    }
}
