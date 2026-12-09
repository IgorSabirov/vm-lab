// A radial normal-momentum probe using the Einstein--scalar equations from vm-lab #253.
#define main upstream_main
#include "evolve.cpp"
#undef main
#include <sstream>
using std::vector;
constexpr double W=.22331315034227964, FC=1.5/(1-W*W); // exact center passed on command line
constexpr double centerX=5.4, width=1.6, alpha=.1, probeWidth=.35;
double bump(double z){return std::abs(z)<1?std::exp(1.-1./(1.-z*z)):0.;}
struct Stepper{
    Model g; State y,k1,k2,k3,k4,temp;
    Stepper(double dx,int n,double smooth,double depth,double central):g(alpha,dx,smooth,false,n),y(n),k1(n),k2(n),k3(n),k4(n),temp(n){
        for(int i=0;i<n;++i){
            double f=FC-depth*(FC-central)*bump((g.x[i]-centerX)/width);
            y[i]={1,0,f,Z(0,W*f)};
        }
        g.cmc(y,std::sqrt(alpha*(std::norm(y.back().p)+g.pot(y.back().f).v)/3.));
    }
    void step(double h){
        g.rhs(y,k1);update(temp,y,k1,h/2);g.rhs(temp,k2);update(temp,y,k2,h/2);
        g.rhs(temp,k3);update(temp,y,k3,h);g.rhs(temp,k4);
        for(size_t i=0;i<y.size();i++){
            auto add=[&](auto field){y[i].*field+=h/6*(k1[i].*field+2.*(k2[i].*field)+2.*(k3[i].*field)+k4[i].*field);};
            add(&Point::f);add(&Point::p);add(&Point::b);add(&Point::c);add(&Point::A);add(&Point::B);add(&Point::dA);
        }
    }
    void advance(double from,double until){
        while(until-from>1e-12){
            double minA=y[0].A; for(auto &p:y)minA=std::min(minA,p.A);
            double h=std::min(.23*g.dx*minA,until-from);
            if(!(h>1e-12))throw std::runtime_error("Invalid time step");
            step(h);from+=h;
        }
    }
    // Proper radial distance on the common pre-probe slice, centered at xc.
    vector<double> distances(double xc) const{
        vector<double> s(y.size(),0);for(size_t i=1;i<y.size();i++)s[i]=s[i-1]+.5*g.dx*(y[i].A+y[i-1].A);
        double pos=xc/g.dx;int j=std::floor(pos);
        double off=s[j]+(pos-j)*(s[j+1]-s[j]);for(double& z:s)z-=off;
        return s;
    }
    // Solve the radial Hamiltonian and momentum constraints at fixed R(x), U(x).
    // Gamma=R'/A, d_t Gamma=alpha R j/2, j=-2 Re(Pi* Phi')/A.
    void constrain(){
        g.initial_geometry(y);
        for(int i=0;i<int(y.size());i++){
            int l=std::max(0,i-1),h=std::min(int(y.size())-1,i+1);
            const double dr=g.r[h]-g.r[l];if(dr<=0)throw std::runtime_error("nonmonotone areal coordinate");
            auto& p=y[i];p.A=g.m[i].A;
            p.dA=p.A*((g.u[h]-g.u[l])+alpha*g.r[i]*std::real(std::conj(p.p)*(y[h].f-y[l].f)))/dr;
            p.B=i?(g.L[i]/g.r[i]-g.u[i]*g.u[i])/((1+g.m[i].g)*g.x[i]*g.x[i]):
              .5*(alpha*g.m[i].rho*p.b*p.b/3-p.c*p.c);
        }
    }
};
template<class T> T sample(const vector<double>& s,const vector<T>& v,double off){
    auto it=std::lower_bound(s.begin(),s.end(),off);int i=it-s.begin();
    if(i<=0||i>=int(s.size()))throw std::runtime_error("probe outside grid");
    double w=(off-s[i-1])/(s[i]-s[i-1]); return (1.-w)*v[i-1]+w*v[i];
}
int main(int argc,char**argv){
    // mode depth dx smoothing t_probe|scan_end epsilon output central localaxis box [horizon]
    if(argc<11)return 2;
    std::string mode=argv[1];double depth=std::stod(argv[2]),dx=std::stod(argv[3]),smooth=std::stod(argv[4]),
      t0=std::stod(argv[5]),eps=std::stod(argv[6]),central=std::stod(argv[8]),box=std::stod(argv[10]);
    bool local=std::stoi(argv[9]);int n=std::round(box/dx)+1,j=std::round(centerX/dx);
    std::ofstream out(argv[7]);out<<std::setprecision(15);
    Stepper defect(dx,n,smooth,depth,central);
    if(mode=="scan"){
        out<<"t,density,mean_density,patch_max_error,charge_ratio,rho_ratio,radius,b_bg,mean_charge,mean_energy\n";
        for(int k=0;k<=std::round(t0*40);k++){
            double t=k/40.;if(k)defect.advance((k-1)/40.,t);
            defect.g.geometry(defect.y);auto &y=defect.y;auto &g=defect.g;
            auto s=defect.distances(centerX);double nbg=std::norm(y.back().f),sum=0,avg=0,worst=0,charge=0,energy=0;
            for(int i=1;i<n;i++)if(std::abs(s[i])<probeWidth){
                double w=bump(s[i]/probeWidth)*y[i].A*g.r[i]*g.r[i],d=std::norm(y[i].f)/nbg;
                sum+=w;avg+=w*d;charge+=w*g.m[i].qden/g.m.back().qden;energy+=w*g.m[i].rho/g.m.back().rho;worst=std::max(worst,std::abs(d-1));
            }
            out<<t<<','<<std::norm(y[j].f)/nbg<<','<<avg/sum<<','<<worst<<','<<g.m[j].qden/g.m.back().qden<<','<<g.m[j].rho/g.m.back().rho<<','<<g.r[j]<<','<<y.back().b<<','<<charge/sum<<','<<energy/sum<<'\n';
        }return 0;
    }
    Stepper bg(dx,n,smooth,0,central);
    // Use the same sequence of output-time breaks as the scan.
    for(int k=0;k/40.<t0-1e-12;k++){double end=std::min(t0,(k+1)/40.);defect.advance(k/40.,end);bg.advance(k/40.,end);}
    const double xcBg=centerX*defect.y[j].b/bg.y[j].b;
    const Z axis=Z(0,1)*bg.y[j].f/std::abs(bg.y[j].f);
    out<<"site,perturbation,lag,s,re,im,n,bg_n,patch_mean,patch_error,q_ratio,rho_ratio\n";
    for(int site=0;site<2;site++){
        Stepper& base=site?defect:bg;
        auto s=base.distances(site?centerX:xcBg);
        base.g.geometry(base.y);
        const auto nbg=std::norm(bg.y.back().f);double sw=0,sm=0,err=0;
        for(int i=1;i<n;i++)if(std::abs(s[i])<probeWidth){double d=std::norm(base.y[i].f)/nbg,w=bump(s[i]/probeWidth)*base.y[i].A*base.g.r[i]*base.g.r[i];sw+=w;sm+=w*d;err=std::max(err,std::abs(d-1));}
        const double qr=base.g.m[j].qden/base.g.m.back().qden,rhor=base.g.m[j].rho/base.g.m.back().rho;
        for(int sign=-1;sign<=1;sign++){
            Stepper a=base;
            for(int i=0;i<n;i++)if(std::abs(s[i])<probeWidth){
                Z dir=local?Z(0,1)*a.y[i].f/std::abs(a.y[i].f):axis;
                a.y[i].p+=sign*eps*bump(s[i]/probeWidth)*dir;
            }
            a.constrain(); // also reconstruct the unforced baseline
            const double duration=argc>11?std::stod(argv[11]):3.;
            for(int k=0;k<=std::round(duration*20);k++){
                double tau=k/20.;if(k)a.advance((k-1)/20.,tau);
                vector<Z> f(n);for(int i=0;i<n;i++)f[i]=a.y[i].f;
                for(int side:{-1,1})for(int m=3;m<=8;m++){
                    double off=side*.2*m;Z v=sample(s,f,off);
                    out<<site<<','<<sign<<','<<tau<<','<<off<<','<<v.real()<<','<<v.imag()<<','<<std::norm(v)<<','<<std::norm(a.y.back().f)<<','<<sm/sw<<','<<err<<','<<qr<<','<<rhor<<'\n';
                }
            }
        }
    }
}
