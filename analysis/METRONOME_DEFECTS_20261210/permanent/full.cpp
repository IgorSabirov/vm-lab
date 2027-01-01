// Finite ensemble on one freely translating damped base. All velocities v are relative.
#include <algorithm>
#include <cmath>
#include <vector>

struct Particle { double q, v; };
inline double drive(double q, double b, int s) {
    double z = 16*q*q;
    return s*(1.0-b*z/(1.0+z));
}
inline Particle advance(Particle y, double b, int s, double base_acc, double h) {
    // Classical RK4 for a local relay interval with a linearly extrapolated base speed.
    double k1 = drive(y.q,b,s) - y.v - base_acc;
    double v2 = y.v + .5*h*k1;
    double k2 = drive(y.q+.5*h*y.v,b,s) - v2 - base_acc;
    double v3 = y.v + .5*h*k2;
    double k3 = drive(y.q+.5*h*v2,b,s) - v3 - base_acc;
    double v4 = y.v + h*k3;
    double k4 = drive(y.q+h*v3,b,s) - v4 - base_acc;
    return {y.q+h*(y.v+2*(v2+v3)+v4)/6, y.v+h*(k1+2*(k2+k3)+k4)/6};
}
extern "C" int particles(int n, int nB, int defect_index, double delta, const double* init, const int* dirs,
                         int steps, double h, double save_after, int cap,
                         double* ticks, int* counts, double* diagnostics, double* output, int store_steps) {
    constexpr double eta=.08, c=.38, H=.25;
    const double mu = eta/n;
    double base = init[0], vmean = 0;
    if (n%2 || nB%2 || steps<store_steps) return 2;
    std::vector<double> b(n);
    std::vector<int> s(dirs,dirs+n);
    std::vector<Particle> y(n);
    for (int i=0;i<n;i++) {
        y[i]={init[1+i],init[1+n+i]};

        b[i]=(i<n-nB ? 0 : .1) + (i==defect_index ? delta : 0);
    }
    for (int i=0; i<n; i+=2) vmean+=(y[i].v+y[i+1].v)/n;
    double momentum=base+eta*vmean;
    double maxbase=0, maxsignal=0;
    for (int j=0;j<steps;j++) {
        double force=0;
        for (int i=0;i<n;i+=2) {
            double left=drive(y[i].q,b[i],s[i])-y[i].v;
            double right=drive(y[i+1].q,b[i+1],s[i+1])-y[i+1].v;
            force+=left+right;
        }
        const double acc=(-c*base-mu*force)/(1-eta), pred=base+h*acc;
        double vtotal=0, qtotal=0;
        for (int i=0;i<n;i++) {
            Particle start=y[i], end=advance(start,b[i],s[i],acc,h);
            if (s[i]*end.q>=H) {
                double lo=0, hi=h, u=h;
                for (int it=0;it<42;it++) {
                    const double err=end.q-s[i]*H;
                    if (std::abs(err)<1e-14) break;
                    if (s[i]*err>=0) hi=u; else lo=u;
                    const double trial=u-err/end.v;
                    u=(lo<trial && trial<hi)?trial:.5*(lo+hi);
                    end=advance(start,b[i],s[i],acc,u);
                }
                const double when=j*h+u;
                if (s[i]>0 && when>=save_after) {
                    if (counts[i]>=cap) return 1;
                    ticks[i*cap+counts[i]++]=when;
                }
                s[i]*=-1;
                end=advance(end,b[i],s[i],acc,h-u);
            }
            y[i]=end;
            if (i%2==1) {
                vtotal+=y[i-1].v+end.v;
                qtotal+=y[i-1].q+end.q;
            }
        }
        // Discrete momentum balance P=V+eta*mean(v), dP/dt=-c*V.
        double next=(momentum-.5*c*h*base-eta*(vtotal/n+pred))/(1-eta+.5*c*h);
        const double correction=pred-next;
        for (auto& p : y) p.v+=correction;
        momentum-=.5*c*h*(base+next);
        base=next;
        if (j>=steps-store_steps) {
            double* row=output+(j-steps+store_steps)*(1+3*n);
            row[0]=base;
            for (int i=0;i<n;i++) {
                row[1+i]=y[i].q; row[1+n+i]=y[i].v; row[1+2*n+i]=s[i];
            }
        }
        maxbase=std::max(maxbase,std::abs(base));
        maxsignal=std::max(maxsignal,std::hypot(qtotal/n,vtotal/n+correction));
    }
    diagnostics[0]=maxbase; diagnostics[1]=maxsignal;
    return 0;
}
