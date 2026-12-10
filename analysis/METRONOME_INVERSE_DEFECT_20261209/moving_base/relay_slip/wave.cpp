#include <array>
#include <algorithm>
#include <cmath>
using State=std::array<double,8>;   // two base speeds, three positions, three relative speeds
using Dir=std::array<int,3>;
struct Model {std::array<double,3> mass,shape; std::array<int,3> base; std::array<double,2> active; bool clamped; double focal_gain;};
State rhs(const State& y,const Dir& s,const Model& m){
    State d{}; std::array<double,3> f{};
    for(int j=0;j<3;j++){
        double u=4*y[2+j];
        f[j]=s[j]*(1-m.shape[j]*u*u/(1+u*u))-y[5+j];
        d[m.base[j]]-=m.mass[j]*f[j];
    }
    for(int g=0;g<2;g++)d[g]=(d[g]-.38*y[g])/(1-m.active[g]);
    for(int j=0;j<3;j++){d[2+j]=y[5+j];d[5+j]=f[j]-d[m.base[j]];}
    d[5]-=(m.focal_gain-1)*d[m.base[0]];
    if(m.clamped){d[2]=0;d[5]=0;}
    return d;
}
State shift(State a,const State& k,double h){for(unsigned i=0;i<a.size();i++)a[i]+=h*k[i];return a;}
State advance(State a,const Dir& s,const Model& m,double h){
    State k1=rhs(a,s,m),k2=rhs(shift(a,k1,h/2),s,m),k3=rhs(shift(a,k2,h/2),s,m),k4=rhs(shift(a,k3,h),s,m);
    for(unsigned i=0;i<a.size();i++)a[i]+=h*(k1[i]+2*k2[i]+2*k3[i]+k4[i])/6;
    return a;
}
extern "C" int evolve(const double* init,const int* dirs,int target,int cut,int steps,double h,
                      double tail,double gain,int passive,double* last,int* lastdirs,double* events,int* ids,int cap){
    State y;Dir s;std::copy_n(init,8,y.begin());std::copy_n(dirs,3,s.begin());
    Model m{{.00008,(300-(target==0))*.00008,(700-(target==1))*.00008},
            {target*.1,0,.1},{int(cut==1),0,0},{},cut==2,gain};
    if(passive){m.mass[2]+=m.mass[0];m.mass[0]=0;}
    if(m.clamped)m.mass[0]=0;
    for(int j=0;j<3;j++)m.active[m.base[j]]+=m.mass[j];
    int count=0;
    for(int i=0;i<=steps;i++){
        double left=(i==steps)?tail:h;
        double t=i*h;
        while(left>1e-13){
            const State end=advance(y,s,m,left);
            std::array<double,3> roots{2*left,2*left,2*left};
            for(int j=0;j<3;j++)if(s[j]*end[2+j]>=.25){
                double lo=0,hi=left,dt=left; State z=end;
                for(int it=0;it<50;it++){
                    double err=z[2+j]-s[j]*.25;
                    if(std::abs(err)<2e-15)break;
                    if(s[j]*err>=0)hi=dt;else lo=dt;
                    double next=dt-err/z[5+j];
                    dt=(lo<next && next<hi)?next:(lo+hi)/2;
                    z=advance(y,s,m,dt);
                }
                roots[j]=dt;
            }
            double dt=*std::min_element(roots.begin(),roots.end());
            if(dt>left){y=end;break;}
            y=advance(y,s,m,dt);t+=dt;left-=dt;
            for(int j=0;j<3;j++)if(std::abs(roots[j]-dt)<2e-12){
                if(s[j]>0){
                    if(count>=cap)return -1;
                    events[count]=t;ids[count++]=j;
                }
                s[j]*=-1;
            }
        }
    }
    std::copy(y.begin(),y.end(),last);std::copy(s.begin(),s.end(),lastdirs);
    return count;
}
