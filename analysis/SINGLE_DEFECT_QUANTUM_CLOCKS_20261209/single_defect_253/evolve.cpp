// Synchronous spherical Einstein--complex-Klein--Gordon in comoving radial labels.
// M = v = 1. Positive current q is outward energy flux in the normal frame.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using Z=std::complex<double>;
constexpr double pi=3.14159265358979323846;
struct Point { double b=0,c=0; Z f=0,p=0; double A=1,dA=0,B=0; };
using State=std::vector<Point>;
struct Geo { double r,u,g,A,rho,pr,j,L,qden,jcharge; };
struct Potential { double v, force; }; // force times Phi = dV/d(Phi*)
struct Model {
    double alpha,dx,epsSmooth; bool massless;
    std::vector<double> x;
    std::vector<Geo> m;
    std::vector<double> r,u,L;
    std::vector<Z> face;
    Model(double a,double d,double smooth,bool ml,int n):alpha(a),dx(d),epsSmooth(smooth),massless(ml),x(n),m(n),r(n),u(n),L(n),face(n) {
        for(int i=0;i<n;i++) x[i]=i*dx;
    }
    Potential pot(Z field) const {
        if(massless) return {0,0};
        double f=std::abs(field), z=f-1, q=std::max(0.,z),dq=z>0?1.:0.;
        if(epsSmooth>0 && std::abs(z)<epsSmooth){
            q=(z+epsSmooth)*(z+epsSmooth)/(4*epsSmooth);
            dq=(z+epsSmooth)/(2*epsSmooth);
        }
        return {f*f-3*q,1-(f>0?1.5*dq/f:0.)};
    }
    // Integrate the discontinuous force fraction across the nodal control volume.
    // A displacement smaller than dx then changes the force continuously.
    Z force(const State& y,int i) const {
        const Z f=y[i].f;
        if(massless || epsSmooth>0 || i==0 || i+1==(int)y.size())
            return pot(f).force*f;
        double center=std::abs(f);
        double left=.5*(center+std::abs(y[i-1].f)),right=.5*(center+std::abs(y[i+1].f));
        if(std::min({left,center,right})>=1.)return f-1.5*f/center;
        if(std::max({left,center,right})<=1.)return f;
        double x0=x[i],xl=x0-.5*dx,xr=x0+.5*dx;
        auto volume=[](double a,double b){return (b-a)*(a*a+a*b+b*b);};
        auto above=[&](double a,double b,double fa,double fb){
            if(fa>=1 && fb>=1) return volume(a,b);
            if(fa<=1 && fb<=1) return 0.;
            double crossing=a+(b-a)*(1.-fa)/(fb-fa);
            return fa>1?volume(a,crossing):volume(crossing,b);
        };
        double fraction=(above(xl,x0,left,center)+above(x0,xr,center,right))/volume(xl,xr);
        return f-1.5*fraction*f/std::max(center,1e-15);
    }
    void initial_geometry(const State& y) {
        int n=y.size(); L[0]=0;
        for(int i=0;i<n;i++){r[i]=x[i]*y[i].b; u[i]=x[i]*y[i].c;}
        for(int i=1;i<n;i++){
            // Hamiltonian constraint in areal radius: L=2G*m, L'+a*r*|f_r|^2 L = a*r^2*[|Pi-U*f_r|^2+|f_r|^2+V].
            double dr=r[i]-r[i-1];
            if(!(dr>0.0)) throw std::runtime_error("radial coordinate crossing");
            double mid=(r[i]+r[i-1])/2;
            Z grad=(y[i].f-y[i-1].f)/dr;
            Z p=(y[i].p+y[i-1].p)*.5;
            double vel=.5*(u[i]+u[i-1]);
            double v=.5*(pot(y[i].f).v+pot(y[i-1].f).v);
            double h=alpha*mid*std::norm(grad)*dr;
            double dv=dr*(r[i]*r[i]+r[i]*r[i-1]+r[i-1]*r[i-1])/3.;
            double src=alpha*dv*(std::norm(p-vel*grad)+std::norm(grad)+v);
            double weight=h>1e-8?-std::expm1(-h)/h:1-.5*h+h*h/6;
            L[i]=std::exp(-h)*L[i-1]+weight*src;
        }
        for(int i=0;i<n;i++){
            int lo=std::max(i-1,0),hi=std::min(i+1,n-1);
            double rp=(r[hi]-r[lo])/(dx*(hi-lo));
            double g2=i?1+u[i]*u[i]-L[i]/r[i]:1;
            if(!(g2>0) || !std::isfinite(g2)) throw std::runtime_error("Gamma squared lost positivity");
            double g=std::sqrt(g2),A=rp/g;
            Z d=(i==0?Z(0):(y[hi].f-y[lo].f)/(r[hi]-r[lo])*g);
            double kinetic=std::norm(y[i].p)+std::norm(d);
            double v=pot(y[i].f).v;
            m[i]={r[i],u[i],g,A,kinetic+v,kinetic-v,-2*std::real(std::conj(y[i].p)*d),L[i],
                  2*std::imag(std::conj(y[i].f)*y[i].p),-2*std::imag(std::conj(y[i].f)*d)};
        }
    }
    double curvature(const State& y,int i) const {
        const auto& p=y[i];
        if(i==0) return alpha*(std::norm(p.p)+pot(p.f).v)/3.;
        return (p.c*p.c+2*p.B-x[i]*x[i]*p.B*p.B)/(p.b*p.b);
    }
    void geometry(const State& y) {
        int n=y.size();
        for(int i=0;i<n;i++){r[i]=x[i]*y[i].b;u[i]=x[i]*y[i].c;}
        for(int i=0;i<n;i++){
            auto& p=y[i];double G=1.-x[i]*x[i]*p.B;
            if(!(p.A>0 && p.b>0 && std::isfinite(p.A+p.b+p.B+p.c)))
                throw std::runtime_error("Gaussian normal chart degenerate");
            int lo=std::max(0,i-1),hi=std::min(n-1,i+1);
            Z df=i?(y[hi].f-y[lo].f)/(dx*(hi-lo)*p.A):Z(0);
            double kin=std::norm(p.p)+std::norm(df),v=pot(p.f).v;
            double Lval=curvature(y,i)*r[i]*r[i]*r[i];
            m[i]={r[i],u[i],G,p.A,kin+v,kin-v,-2*std::real(std::conj(p.p)*df),Lval,
                  2*std::imag(std::conj(p.f)*p.p),-2*std::imag(std::conj(p.f)*df)};
        }
    }
    void rhs(const State& y,State& dy) {
        geometry(y);
        int n=y.size();
        for(int i=0;i<n-1;i++){
            double rf=(r[i]+r[i+1])*.5;
            face[i]=rf*rf*(y[i+1].f-y[i].f)/(dx*.5*(m[i].A+m[i+1].A));
        }
        for(int i=0;i<n;i++){
            const Point& p=y[i]; const Geo& z=m[i];
            double ht=p.c/p.b;
            double hr=p.dA/p.A;
            double e=curvature(y,i);
            double pt=2*std::norm(p.p)-z.rho;
            double j_over_x=i?z.j/x[i]:-4.*std::real(std::conj(p.p)*(y[1].f-p.f))/(dx*dx*p.A);
            Z lap;
            if(i==0) lap=6.*(y[1].f-p.f)/(dx*dx*z.A*z.A);
            else if(i==n-1) lap=0.; // homogeneous exterior; finite-domain controls reported separately
            else lap=(face[i]-face[i-1])/(z.A*p.b*p.b*(x[i]*x[i]+dx*dx/12)*dx);
            dy[i]={p.c,-.5*p.b*(e+alpha*z.pr),p.p,
                   lap-(hr+2*ht)*p.p-force(y,i),
                   p.dA,p.A*(e+.5*alpha*(z.pr-z.rho-2*pt)),-.5*alpha*p.b*j_over_x};
        }
    }
    void cmc(State& y,double H) {
        // Constant mean curvature on the seed slice, including perturbation flux.
        double integral=0; y[0].c=H;
        for(int i=1;i<(int)y.size();i++){
            double xm=(x[i]+x[i-1])*.5;
            Z pm=(y[i].p+y[i-1].p)*.5;
            integral+=xm*xm*xm*std::real(std::conj(pm)*(y[i].f-y[i-1].f));
            y[i].c=H-alpha*integral/(x[i]*x[i]*x[i]);
        }
        initial_geometry(y);
        for(int i=0;i<(int)y.size();i++){
            y[i].A=m[i].A;y[i].dA=m[i].A*(3*H-2*y[i].c);
            y[i].B=i?(L[i]/(x[i]*x[i]*x[i])-y[i].c*y[i].c)/(1+m[i].g):
                        .5*(alpha*m[0].rho/3-H*H);
        }
    }
};
void update(State& out,const State& y,const State& dy,double h) {
    for(size_t i=0;i<y.size();i++)out[i]={y[i].b+h*dy[i].b,y[i].c+h*dy[i].c,y[i].f+h*dy[i].f,y[i].p+h*dy[i].p,y[i].A+h*dy[i].A,y[i].dA+h*dy[i].dA,y[i].B+h*dy[i].B};
}
void data_row(std::ostream& f,double t,int i,const Point& p,const Geo& z) {
    f<<t<<','<<i<<','<<z.r<<','<<p.b<<','<<z.u<<','<<z.g<<','<<z.A<<','<<p.f.real()<<','<<p.f.imag()<<','<<p.p.real()<<','<<p.p.imag()<<','<<z.rho<<','<<z.pr<<','<<z.j<<','<<z.L<<','<<z.qden<<','<<z.jcharge<<'\n';
}
int main(int argc,char** argv) {
    if(argc!=9 && argc!=10) return 2;
    double hold=argc==10?std::stod(argv[9]):.4;
    double alpha=std::stod(argv[1]),dx=std::stod(argv[2]),end=std::stod(argv[3]),smooth=std::stod(argv[4]);
    bool massless=std::stoi(argv[5]);std::string prefix=argv[7];double join=std::stod(argv[8]);
    std::ifstream in(argv[6]); if(!in) return 2;
    double f,v,p,q;State y;
    while(in>>f>>v>>p>>q)y.push_back({1,0,{f,v},{p,q}});
    int n=y.size(); if(n<16) return 2;
    Model g(alpha,dx,smooth,massless,n);
    double bg=std::norm(y.back().p)+g.pot(y.back().f).v;
    g.cmc(y,std::sqrt(alpha*bg/3));
    State work(n),k1(n),k2(n),k3(n),k4(n);
    std::ofstream series(prefix+"-series.csv"),profiles(prefix+"-profiles.csv"),events(prefix+"-events.csv");
    for(auto* out:{&series,&profiles,&events}) *out<<std::setprecision(13);
    profiles<<"t,i,R,b,U,Gamma,A,re,im,pre,pim,rho,pr,j,twogm,charge,charge_flux\n";
    series<<"t,f0,q0,rho0,fbg,qbg,rhobg,b_bg,nu0,wall_R,peak_R,peak_excess,min_out_factor,min_Gamma,min_Rprime,outer_causal_label,max_gamma_constraint,min_U_over_R,min_future_margin_fd";
    for(int id=0;id<5;id++)series<<",R"<<id<<",twogm"<<id<<",energy_flux"<<id<<",twogm_dot"<<id<<",Q"<<id<<",q_flux"<<id;
    series<<"\n";events<<"t,kind,R,twogm,theta_in,integrated_twogm,x_out,previous_t,R_fd,theta_in_fd,local_gamma_error,interior_nodes\n";
    const std::array<double,5> tubes={join,8.,12.,1.,2.};
    double t=0,next=.0,snapshot=0,causal=0,lastT=0,lastSpeed=0;
    double firstTrapped=-1,lastRecorded=-1;
    for(;;){
        try {g.geometry(y);}catch(const std::exception& ex){std::cerr<<ex.what()<<" at "<<t<<"\n";return 3;}
        double maxSpeed=0,minOut=1e100,minG=1e100,minRp=1e100;
        double maxGammaError=0,minExpansion=1e100,minMargin=1e100,fdR=-1.,fdTheta=0.,localErr=0.,priorFd=1.,priorMinus=-1.;int interior=0;bool trapped=false;double outerR=0,innerTheta=0,outerMass=0,enclosed=0,xOut=0,integral=0;
        for(int i=0;i<n;i++){
            auto& z=g.m[i];maxSpeed=std::max(maxSpeed,1/z.A);
            minG=std::min(minG,z.g);minRp=std::min(minRp,z.g*z.A);
            minExpansion=std::min(minExpansion,y[i].c/y[i].b);
            int il=std::max(0,i-1),ih=std::min(n-1,i+1);
            double gammaFD=i?(g.r[ih]-g.r[il])/((ih-il)*dx*z.A):1.;
            if(i>0 && i+1<n && g.x[i]<=16)
                maxGammaError=std::max(maxGammaError,std::abs(gammaFD-z.g)/std::max(1.,std::abs(z.g)));
            double fdPlus=z.u+gammaFD,fdMinus=z.u-gammaFD;
            minMargin=std::min(minMargin,z.u+std::abs(gammaFD));
            if(i && priorFd<0 && fdPlus>=0 && priorMinus<0 && fdMinus<0){
                double w=-priorFd/(fdPlus-priorFd);
                fdR=g.r[i-1]+w*(z.r-g.r[i-1]);
                fdTheta=2.*((1.-w)*priorMinus+w*fdMinus)/fdR;
            }
            priorFd=fdPlus;priorMinus=fdMinus;
            if(z.u < -std::abs(z.g)) ++interior;
            minOut=std::min(minOut,z.u+z.g);
            double oldL=integral;
            if(i){
                auto& a=g.m[i-1];
                integral+=.5*alpha*((z.r*z.r*z.rho+a.r*a.r*a.rho)*(z.r-a.r)
                           +dx*(z.r*z.r*z.j*z.A*z.u+a.r*a.r*a.j*a.A*a.u));
            }
            if(i && z.u+z.g>=0){
                auto& prev=g.m[i-1]; double a=prev.u+prev.g,b=z.u+z.g;
                if(a<0 && prev.u-prev.g<0 && z.u-z.g<0){
                    double frac=-a/(b-a);
                    outerR=prev.r+frac*(z.r-prev.r);
                    innerTheta=2*((1-frac)*(prev.u-prev.g)+frac*(z.u-z.g))/outerR;
                    outerMass=prev.L+frac*(z.L-prev.L);
                    enclosed=oldL+frac*(integral-oldL);
                    xOut=g.x[i-1]+frac*dx;
                    localErr=std::abs(gammaFD-z.g);
                    trapped=true;
                }
            }
        }
        double previousT=lastT; causal+=(t-lastT)*.5*(lastSpeed+maxSpeed); lastT=t;lastSpeed=maxSpeed;
        bool first=trapped && firstTrapped<0;
        if(first)firstTrapped=t;
        if(trapped && (first || t-lastRecorded>=.02 || t>=firstTrapped+hold-1e-9)){lastRecorded=t;events<<t<<",future_outer,"<<outerR<<','<<outerMass<<','<<innerTheta<<','<<enclosed<<','<<xOut<<','<<previousT<<','<<fdR<<','<<fdTheta<<','<<localErr<<','<<interior<<'\n';}
        bool finish=firstTrapped>=0 && t>=firstTrapped+hold-1e-9;
        if(t+1e-9>=next || first || finish){
            double wall=-1,peakR=0,peak=-1e100;
            for(int i=1;i<n&&g.x[i]<=16;i++){
                double a=std::abs(y[i-1].f)-1,b=std::abs(y[i].f)-1;
                if(wall<0 && a<0 && b>=0)wall=g.r[i-1]+(-a/(b-a))*(g.r[i]-g.r[i-1]);
                double d=g.m[i].rho-g.m.back().rho;
                if(d>peak){peak=d;peakR=g.r[i];}
            }
            series<<t<<','<<std::abs(y[0].f)<<','<<g.m[0].qden<<','<<g.m[0].rho<<','<<std::abs(y.back().f)<<','<<g.m.back().qden<<','<<g.m.back().rho<<','<<y.back().b<<','<<1-std::norm(y[0].f)/std::norm(y.back().f)<<','<<wall<<','<<peakR<<','<<peak<<','<<minOut<<','<<minG<<','<<minRp<<','<<g.x.back()-causal<<','<<maxGammaError<<','<<minExpansion<<','<<minMargin;
            for(double x:tubes){
                int i=std::min(int(std::round(x/dx)),n-1);auto& z=g.m[i];
                double Q=0;
                for(int j=1;j<=i;j++){
                    auto& a=g.m[j-1];auto& b=g.m[j];
                    Q+=.5*dx*(a.r*a.r*a.A*a.qden+b.r*b.r*b.A*b.qden);
                }
                series<<','<<z.r<<','<<z.L<<','<<4*pi*z.r*z.r*z.j<<','<<-alpha*z.r*z.r*(z.pr*z.u+z.j*z.g)<<','<<4*pi*Q<<','<<4*pi*z.r*z.r*z.jcharge;
            }
            series<<'\n';if(t+1e-9>=next)next+=.125;
        }
        if(t+1e-9>=snapshot || first || finish || t>=end-1e-10) {
            int stride=std::max(1,int(std::round(.12/dx)));
            for(int i=0;i<n;i+=stride)data_row(profiles,t,i,y[i],g.m[i]);
            if(t+1e-9>=snapshot)snapshot+=1.;
        }
        if(finish || t>=end-1e-10)break;
        double dt=std::min({.24*dx/maxSpeed,.045,end-t,next-t,snapshot-t});
        if(firstTrapped>=0)dt=std::min(dt,firstTrapped+hold-t);
        if(!(dt>1e-9)){std::cerr<<"Gaussian chart timestep collapse at "<<t<<"\n";return 3;}
        try{
            g.rhs(y,k1);update(work,y,k1,dt/2);
            g.rhs(work,k2);update(work,y,k2,dt/2);
            g.rhs(work,k3);update(work,y,k3,dt);
            g.rhs(work,k4);
        }catch(const std::exception& ex){std::cerr<<ex.what()<<" at "<<t<<"\n";return 3;}
        for(int i=0;i<n;i++){
            y[i].b+=dt/6*(k1[i].b+2*k2[i].b+2*k3[i].b+k4[i].b);
            y[i].c+=dt/6*(k1[i].c+2*k2[i].c+2*k3[i].c+k4[i].c);
            y[i].A+=dt/6*(k1[i].A+2*k2[i].A+2*k3[i].A+k4[i].A);
            y[i].dA+=dt/6*(k1[i].dA+2*k2[i].dA+2*k3[i].dA+k4[i].dA);
            y[i].B+=dt/6*(k1[i].B+2*k2[i].B+2*k3[i].B+k4[i].B);
            y[i].f+=dt/6*(k1[i].f+2.*k2[i].f+2.*k3[i].f+k4[i].f);
            y[i].p+=dt/6*(k1[i].p+2.*k2[i].p+2.*k3[i].p+k4[i].p);
        }
        t+=dt;
    }
    return 0;
}
