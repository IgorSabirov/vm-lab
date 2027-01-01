#include "active.cpp"
// No change to rates(). One pulse, if selected, at a positive central crossing.
static State step(const State &y,double h,double delta){
    const auto a=rates(y,delta), b=rates(shift(y,a,h/2),delta);
    const auto d=rates(shift(y,b,h/2),delta), e=rates(shift(y,d,h),delta);
    State z=y;
    for(int i=0;i<16;++i) z[i]+=h*(a[i]+2*b[i]+2*d[i]+e[i])/6;
    return z;
}
static double crossDt(const State &y,const State &z,int i,double h,double d){
    if(z[i]==0) return h;
    double dt=h*(-y[i])/(z[i]-y[i]);
    for(int it=0;it<2;it++){
        auto r=step(y,dt,d);
        dt=std::clamp(dt-r[i]/r[8+i],0.,h);
    }
    return dt;
}
extern "C" int batch(int size,const double* x,double delta,double h,int n,int action,
                     int cap, double *out, double* v){
    int fail=0;
    #pragma omp parallel for reduction(+:fail) schedule(dynamic,2)
    for(int row=0;row<size;row++){
        State y{}; for(int i=0;i<7;i++)y[9+i]=x[7*row+i];
        auto dest=out+row*7*cap;
        auto vel=v+row*n;
        int count[8]={};
        bool fired=false, invalid=false;
        auto record=[&](const State &a,const State &b,double start,double width){
            if(width<=0) return;
            for(int j=1;j<=7;++j) if(a[j]<0 && b[j]>=0){
                if(count[j]>=cap){invalid=true;continue;}
                const double dt=crossDt(a,b,j,width,delta);
                dest[(j-1)*cap+count[j]]=start+dt;
                if(j==1 && count[1]<n)vel[count[1]]=step(a,dt,delta)[9];
                count[j]++;
            }
        };
        for(int iter=0;count[1]<n && iter*h<2*(n+1) && !invalid;++iter){
            const double t=iter*h;
            State z=step(y,h,delta);
            if(action && !fired && count[1]+1==action && y[1]<0 && z[1]>=0){
                double dt=crossDt(y,z,1,h,delta);
                auto a=step(y,dt,delta);a[1]=0;
                record(y,a,t,dt);
                if(a[5]!=a[6]) invalid=true;
                a[13]+=.35; a[14]-=.35;
                z=step(a,h-dt,delta);
                record(a,z,t+dt,h-dt);
                fired=true;
            }else record(y,z,t,h);
            y=z;
        }
        fail+=(invalid || count[1]!=n || (action && !fired));
    }
    return fail;
}
