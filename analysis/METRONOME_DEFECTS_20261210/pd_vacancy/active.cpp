// Midpoint step for an active relay array with a freely translating base.
// At a crossing the mean motor force is weighted by time on each side.
#include <algorithm>
#include <cmath>
#include <vector>
extern "C" int run(int n, int steps, double h, double save_from, double mass,
    const int *row, const int *col, const double *k, const double *b,
    double *q, double *v, int *s, double *ticks, int *count, int cap) {
    std::vector<double> qmid(n), vmid(n), f(n), a(n), motor(n), alpha(n), dv_event(n);
    double V=0.;
    const double inv=1./(1.-mass*n);
    auto drive=[](double pos,double shape) {
        double u=16.*pos*pos;
        return 1.-shape*u/(1.+u);
    };
    auto evaluate=[&](const double* x,const double* vel, double base, bool crossing) {
        double sum=0.;
        for(int i=0;i<n;++i) {
            double spring=0.;
            for(int j=row[i];j<row[i+1];++j) spring+=k[j]*x[col[j]];
            double signed_drive=s[i]*drive(x[i],b[i]);
            motor[i]=signed_drive;
            if(crossing) signed_drive*=2.*alpha[i]-1.;
            f[i]=signed_drive-vel[i]-spring;
            sum+=f[i];
        }
        return (-.38*base-mass*sum)*inv;
    };
    for(int j=0;j<steps;++j){
        double a0=evaluate(q,v,V,false);
        for(int i=0;i<n;++i) {
            a[i]=f[i]-a0;
            qmid[i]=q[i]+.5*h*v[i]+.125*h*h*a[i];
            vmid[i]=v[i]+.5*h*a[i];
            double pred=q[i]+h*v[i]+.5*h*h*a[i];
            alpha[i]=1.;
            if(s[i]*pred>=.25){
                double dt=h;
                for(int it=0;it<4;++it){
                    double vel=v[i]+dt*a[i];
                    if(std::abs(vel)<1e-12)break;
                    dt=std::clamp(dt-(q[i]+dt*(v[i]+.5*dt*a[i])-s[i]*.25)/vel,0.,h);
                }
                alpha[i]=std::min(dt/h,1.-1e-15);
                vmid[i]-=2.*motor[i]*std::max(0.,.5*h-dt);
            }
        }
        double abar=evaluate(qmid.data(),vmid.data(),V+.5*h*a0,true);
        // Correct the first time moment of a motor reversal, including base recoil.
        double common=0.;
        for(int i=0;i<n;++i){
            dv_event[i]=h*h*motor[i]*alpha[i]*(1.-alpha[i]);
            common+=dv_event[i];
        }
        common*=mass*inv;
        for(int i=0;i<n;++i) {
            double acc=f[i]-abar;
            q[i]+=h*v[i]+.5*h*h*acc+dv_event[i]+common;
            v[i]+=h*acc;
            if(alpha[i]<1.){
                double when=(j+alpha[i])*h;
                if(s[i]>0 && when>=save_from) {
                    if(count[i]>=cap)return 1;
                    ticks[i*cap+count[i]++]=when;
                }
                s[i]=-s[i];
            }
        }
        V+=h*abar;
    }
    return 0;
}
