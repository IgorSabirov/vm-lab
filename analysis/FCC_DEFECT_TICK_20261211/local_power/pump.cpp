// Exact half-steps for damped normal modes, with a constant-energy local kick.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

struct Mode {
    double b,l,A,B,C,D;
    std::array<double,2> q{},v{};
};
int main(int argc,char** argv) {
    if(argc!=10){std::cerr<<"spectrum output dt end impulse_time damping power seed impulse\n";return 2;}
    std::ifstream spec(argv[1]); std::ofstream out(argv[2]);
    if(!spec||!out)return 3;
    const double dt=std::stod(argv[3]), T=std::stod(argv[4]), tp=std::stod(argv[5]);
    const double g=std::stod(argv[6]), P=std::stod(argv[7]), kick=std::stod(argv[9]);
    int seed=std::stoi(argv[8]);
    double mobility=0;
    std::string line;
    std::getline(spec,line);
    std::vector<Mode> modes;
    while(std::getline(spec,line)){
        std::replace(line.begin(),line.end(),',',' '); std::istringstream row(line);
        double l,w; row>>l>>w;
        if(w<1e-24) continue;
        const double z=l-g*g/4, nu=std::sqrt(std::abs(z)), h=dt/2;
        const double co=z>=0?std::cos(nu*h):std::cosh(nu*h);
        const double si=nu<1e-12?h:(z>0?std::sin(nu*h):std::sinh(nu*h))/nu;
        const double exp=std::exp(-g*h/2);
        Mode m{std::sqrt(w),l,exp*(co+g*si/2),exp*si,-exp*l*si,exp*(co-g*si/2)};
        // Displacement in one direction and velocity in another. No rotation rate is specified.
        m.q[0]=m.b*(seed==1?.007:-.023);
        m.v[1]=m.b*(seed==1?.011:.004);
        modes.push_back(m); mobility+=w;
    }
    auto drift=[&](){
        for(auto& m:modes) for(int a=0;a<2;a++){
            double q=m.q[a],v=m.v[a]; m.q[a]=m.A*q+m.B*v; m.v[a]=m.C*q+m.D*v;
        }
    };
    auto port=[&](){
        std::array<double,2> v{};
        for(auto& m:modes)for(int a=0;a<2;a++)v[a]+=m.b*m.v[a];
        return v;
    };
    out<<std::setprecision(13)<<"time,vx,vy,qx,qy,energy,dissipation,impulse_work\n";
    const int sample=std::max(1,int(std::lround(.10/dt)));
    double work=0;
    for(int it=0;it<=std::lround(T/dt);it++){
        if(it==std::lround(tp/dt)&&kick!=0){
            auto v=port(); const double speed=std::hypot(v[0],v[1]);
            // Same canonical impulse, transverse to the instantaneous velocity for every sample.
            double dvx=-mobility*kick*v[1]/speed, dvy=mobility*kick*v[0]/speed;
            work+=(v[0]*dvx+v[1]*dvy+.5*(dvx*dvx+dvy*dvy))/mobility;
            for(auto& m:modes){m.v[0]+=m.b*dvx/mobility; m.v[1]+=m.b*dvy/mobility;}
        }
        if(it%sample==0){
            auto v=port(); double qx=0,qy=0,E=0,diss=0;
            for(auto& m:modes){
                qx+=m.b*m.q[0]; qy+=m.b*m.q[1];
                for(int a=0;a<2;a++){E+=.5*(m.v[a]*m.v[a]+m.l*m.q[a]*m.q[a]);diss+=g*m.v[a]*m.v[a];}
            }
            out<<it*dt<<','<<v[0]<<','<<v[1]<<','<<qx<<','<<qy<<','<<E<<','<<diss<<','<<work<<'\n';
        }
        if(it==std::lround(T/dt))break;
        drift(); auto v=port(); double speed2=v[0]*v[0]+v[1]*v[1];
        if(!(speed2>0)){std::cerr<<"zero port speed\n";return 4;}
        // The exact substep along v injects P*dt for both masses.
        double factor=2*P*dt/(speed2*(std::sqrt(1+2*mobility*P*dt/speed2)+1));
        for(auto& m:modes)for(int a=0;a<2;a++)m.v[a]+=m.b*factor*v[a];
        drift();
    }
}
