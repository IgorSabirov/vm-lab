// Rigid platform, three tangential physical pendula, SI units.
// Coordinates (x,y,yaw,theta0,theta1,theta2), then their velocities.
#include <array>
#include <algorithm>
#include <cmath>
#include <cstring>
using State = std::array<double,12>;
constexpr double g=9.81, plate=.12, body=.13, lower=.019, bob=.0086;
constexpr double mass=body+lower+bob, total=plate+3*mass;
constexpr double arm=bob*.027-lower*.025, I=bob*.027*.027+lower*.025*.025;
constexpr double J=.0041+3*.000029, k=total*g/.35, c=total*.047;
constexpr double rho2=.5*.5+.4*.4, d=.0000024, tau=.0000451;
struct System { double m[6][6]{}, force[6]{}; };
System assembly(const State& y,double r) {
    System a;
    double phi=y[2], w=y[8], sp=std::sin(phi), cp=std::cos(phi);
    const double ux[3]={cp,-.5*cp-.86602540378443865*sp,-.5*cp+.86602540378443865*sp};
    const double uy[3]={sp,-.5*sp+.86602540378443865*cp,-.5*sp-.86602540378443865*cp};
    a.m[0][0]=a.m[1][1]=total;
    a.m[2][2]=J+3*mass*r*r;
    for(int j=0;j<3;j++)
        a.force[j]=-(k*y[j]+c*y[6+j])*(j==2?rho2:1.);
    for(int i=0;i<3;i++) {
        int j=3+i;
        double ex=-uy[i],ey=ux[i], st=std::sin(y[j]),ct=std::cos(y[j]),v=y[j+6];
        double sx=mass*r*ux[i]+arm*st*ex, sy=mass*r*uy[i]+arm*st*ey;
        a.m[0][2]-=sy; a.m[1][2]+=sx; a.m[2][2]+=I*st*st;
        a.m[0][j]=arm*ct*ex; a.m[1][j]=arm*ct*ey; a.m[2][j]=arm*r*ct;
        a.m[j][j]=I;
        a.force[0]+=w*w*sx+2*w*arm*ct*v*ey+arm*st*v*v*ex;
        a.force[1]+=w*w*sy-2*w*arm*ct*v*ex+arm*st*v*v*ey;
        a.force[2]+=arm*r*st*v*v-2*I*st*ct*v*w;
        double sign=std::tanh(v/.05), z=sign*y[j];
        double gate=.5*(std::tanh((z+.192)/.05)-std::tanh((z-.273)/.05));
        a.force[j]=I*st*ct*w*w+arm*g*st-d*v+tau*sign*gate;
    }
    for(int i=0;i<6;i++) for(int j=i+1;j<6;j++) a.m[j][i]=a.m[i][j];
    return a;
}
// The last 3 coordinates have diagonal mass block. Remove constrained rows/columns
// at zero acceleration and eliminate all free pendula before solving the 3x3 block.
void solve(const System& a,int constrained,double out[6]) {
    double s[3][3],b[3];
    for(int i=0;i<3;i++){
        b[i]=a.force[i]; for(int j=0;j<3;j++) s[i][j]=a.m[i][j];
        for(int h=3;h<6;h++) if(!(constrained&(1<<h))) {
            double z=a.m[i][h]/I;
            b[i]-=z*a.force[h];
            for(int j=0;j<3;j++) s[i][j]-=z*a.m[h][j];
        }
    }
    for(int i=0;i<3;i++) if(constrained&(1<<i)) {
        for(int j=0;j<3;j++) s[j][i]=s[i][j]=0;
        s[i][i]=1.; b[i]=0.;
    }
    for(int i=1;i<3;i++) for(int j=0;j<i;j++){
        double z=s[i][j]/s[j][j];
        for(int h=j+1;h<3;h++) s[i][h]-=z*s[j][h];
        b[i]-=z*b[j];
    }
    for(int i=2;i>=0;i--){
        for(int j=i+1;j<3;j++) b[i]-=s[i][j]*out[j];
        out[i]=b[i]/s[i][i];
    }
    for(int h=3;h<6;h++) {
        double f=a.force[h];
        for(int i=0;i<3;i++) f-=a.m[h][i]*out[i];
        out[h]=(constrained&(1<<h))?0.:f/I;
    }
}
State deriv(const State& y,double r,int mask) {
    State v{}; for(int i=0;i<6;i++) v[i]=y[6+i];
    auto a=assembly(y,r); solve(a,mask,v.data()+6); return v;
}
State shift(const State& y,const State& u,double dt) {
    State ans;for(int i=0;i<12;i++) ans[i]=y[i]+dt*u[i];return ans;
}
extern "C" void advance(double* state,double r,int mask,double dt,int n,int stride,double* output) {
    State y; std::copy_n(state,12,y.begin());
    for(int t=0;t<n;t++) {
        auto a=deriv(y,r,mask), b=deriv(shift(y,a,dt*.5),r,mask);
        auto h=deriv(shift(y,b,dt*.5),r,mask), e=deriv(shift(y,h,dt),r,mask);
        for(int i=0;i<12;i++) y[i]+=dt*(a[i]+2*b[i]+2*h[i]+e[i])/6.;
        if(output && (t+1)%stride==0) {std::copy(y.begin(),y.end(),output);output+=12;}
    }
    std::copy(y.begin(),y.end(),state);
}
// Ideal inelastic latch: preserve momenta of all free coordinates. Positions unchanged.
extern "C" void latch(double* state,double r,int mask) {
    State y; std::copy_n(state,12,y.begin());
    auto a=assembly(y,r);
    for(int i=0;i<6;i++){a.force[i]=0.;for(int j=0;j<6;j++) a.force[i]+=a.m[i][j]*y[6+j];}
    solve(a,mask,state+6);
}
extern "C" void matrices(double* state,double r,double* m,double* f) {
    State y;std::copy_n(state,12,y.begin());auto a=assembly(y,r);
    std::memcpy(m,a.m,sizeof(a.m));std::memcpy(f,a.force,sizeof(a.force));
}
