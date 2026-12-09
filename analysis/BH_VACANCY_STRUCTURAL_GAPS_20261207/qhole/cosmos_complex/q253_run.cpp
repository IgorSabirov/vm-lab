// Standalone driver for the patched 3D COSMOS Fmv grid.
#include "cosmos.h"
#include "q253_potential.hpp"
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string>

namespace {
constexpr int ghosts=3, transverse=4, re=24, pr=25, im=26, pi_slot=27;
constexpr double length=8.;
int wrap(int i,int n) { return (i%n+n)%n; }

// COSMOS includes both endpoints. Fill faces, edges, corners and the duplicate
// endpoint directly from independent interior nodes before every RHS evaluation.
void periodic(Fmv& grid, int nx) {
    for (int z=-ghosts;z<=transverse+ghosts;++z)
        for (int y=-ghosts;y<=transverse+ghosts;++y)
            for (int x=-ghosts;x<=nx+ghosts;++x) {
                if (x>=0 && x<nx && y>=0 && y<transverse && z>=0 && z<transverse) continue;
                for (int v=0; v<=pi_slot; ++v)
                    grid.set_bv(z,y,x,v)=grid.get_bv(wrap(z,transverse),wrap(y,transverse),wrap(x,nx),v);
            }
}

struct Config {
    std::string mode;
    double alpha, dt, phase, width;
    int steps, nx;
};

void run(const Config& c, std::ostream& out) {
    const double scale=c.alpha>0. ? std::sqrt(c.alpha/(4.*M_PI)) : 1.;
    const bool wave=c.mode=="wave", crossing=c.mode=="crossing";
    const double fb=wave ? 0.72 : (crossing ? 1.12 : 1.5/(1.-q253::omega*q253::omega));
    if (c.mode=="flrw" && c.width>fb-1.)
        throw std::invalid_argument("smoothing reaches the specified circular background");
    const double radial=crossing ? -0.7 : 0.;
    const double k=wave ? 2.*M_PI/length : 0., omega=wave ? 0. : q253::omega;
    const double rho0=radial*radial+(omega*omega+k*k)*fb*fb+q253::potential(fb,c.width).value;
    const double H0=std::sqrt(c.alpha*rho0/3.);
    Fmv grid(ghosts,c.nx,0,transverse,0,transverse,0,length,0.,length,0.,length,0.,
             0.,false,true,false,c.alpha,c.width);
    grid.initial_params(0.2,0.,0.,0.,0.,c.dt,c.dt,c.dt,0.,0.,H0,0.,0,0.,1.,0.,0.);
    grid.set_exc(false);
    grid.set_mrf(false);
    grid.set_flat();
    for (int z=0;z<transverse;++z)
        for (int y=0;y<transverse;++y)
            for (int x=0;x<c.nx;++x) {
                const double angle=c.phase+k*grid.get_x(x);
                const double a=scale*fb*std::cos(angle), b=scale*fb*std::sin(angle);
                grid.set_bv(z,y,x,0)=1.;
                grid.set_bv(z,y,x,20)=-3.*H0;
                grid.set_bv(z,y,x,re)=a;
                grid.set_bv(z,y,x,im)=b;
                grid.set_bv(z,y,x,pr)=omega*b-radial*a/fb;
                grid.set_bv(z,y,x,pi_slot)=-omega*a-radial*b/fb;
            }
    periodic(grid,c.nx);
    out<<std::setprecision(17)
       <<"t,re,im,dre,dim,ax,ay,H,q,a3q,rho,px,py,Ham_max,Mom_max,mod_spread\n";
    for (int step=0;step<=c.steps;++step) {
        grid.set_t(step*c.dt);
        grid.setv0();
        grid.set_zero_r();
        // BSSN(1) records constraints for the pre-stage slice.
        const auto v=[&](int i){return grid.get_bv(0,0,0,i);};
        const double a=v(re)/scale,b=v(im)/scale,da=-v(pr)/scale,db=-v(pi_slot)/scale;
        const double metric=std::exp(4.*v(13));
        const double ax=std::sqrt(metric*(1.+v(7))), ay=std::sqrt(metric*(1.+v(8)));
        const double H=-v(20)/3., vol=std::exp(6.*v(13)), q=2.*(a*db-b*da);
        // The driver only admits x-dependent initial data with diagonal metric.
        const double gx=std::hypot(grid.get_f_x(0,0,0,re),grid.get_f_x(0,0,0,im))/(scale*ax);
        const double f=std::hypot(a,b), pot=q253::potential(f,c.width).value;
        const double kinetic=da*da+db*db, grad=gx*gx;
        double spread=0.;
        for(int z=0;z<transverse;++z)
            for(int y=0;y<transverse;++y)
                for(int x=0;x<c.nx;++x) {
                    const double local=std::hypot(grid.get_bv(z,y,x,re),grid.get_bv(z,y,x,im))/scale;
                    if (!std::isfinite(local)) throw std::runtime_error("nonfinite field");
                    spread=std::max(spread,std::abs(local-f));
                }
        grid.BSSN(1);
        double ham=0., mom=0.;
        for(int z=0;z<transverse;++z)
            for(int y=0;y<transverse;++y)
                for(int x=0;x<c.nx;++x)
                    for(int j : {1,3,5,7}) {
                        const double val=std::abs(grid.get_con(z,y,x,j));
                        if (!std::isfinite(val)) throw std::runtime_error("nonfinite constraint");
                        double& high=j==1 ? ham : mom;
                        high=std::max(high,val);
                    }
        out<<step*c.dt<<','<<a<<','<<b<<','<<da<<','<<db<<','<<ax<<','<<ay<<','<<H
           <<','<<q<<','<<vol*q<<','<<kinetic+pot+grad<<','<<kinetic-pot+grad
           <<','<<kinetic-pot-grad<<','<<ham<<','<<mom<<','<<spread<<'\n';
        if (step==c.steps) break;
        periodic(grid,c.nx);
        for(int stage=2;stage<=4;++stage) {
            grid.BSSN(stage);
            periodic(grid,c.nx);
        }
    }
}

double number(const char* raw) {
    std::string value(raw);
    size_t end=0;
    const double result=std::stod(value,&end);
    if (end!=value.size() || !std::isfinite(result)) throw std::invalid_argument("invalid number");
    return result;
}
int integer(const char* raw) {
    const double v=number(raw);
    if(v<0. || v>std::numeric_limits<int>::max() || v!=std::floor(v)) throw std::invalid_argument("invalid integer");
    return static_cast<int>(v);
}
}

int main(int argc,char** argv) {
    try {
        if(argc!=9 || (std::string(argv[1])!="flrw" && std::string(argv[1])!="wave" && std::string(argv[1])!="crossing"))
            throw std::invalid_argument("usage: q253_run flrw|wave|crossing alpha dt steps nx phase width output.csv");
        Config c{argv[1],number(argv[2]),number(argv[3]),number(argv[6]),
                 number(argv[7]),integer(argv[4]),integer(argv[5])};
        if(c.alpha<0. || c.width<0. || c.width>=1. || c.nx<4 || c.dt<=0.)
            throw std::invalid_argument("require alpha>=0, 0<=width<1, nx>=4, dt>0");
        std::ofstream out(argv[8]);
        out.exceptions(std::ios::badbit|std::ios::failbit);
        run(c,out);
        return 0;
    } catch(const std::exception& error) {
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
