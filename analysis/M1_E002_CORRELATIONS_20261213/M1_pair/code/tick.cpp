#include "../inputs/active.cpp"
static State rk(const State &y,double h,double delta){
    auto a=rates(y,delta), b=rates(shift(y,a,h/2),delta);
    auto d=rates(shift(y,b,h/2),delta),e=rates(shift(y,d,h),delta);
    State z=y;
    for(int i=0;i<16;i++)z[i]+=h/6*(a[i]+2*b[i]+2*d[i]+e[i]);
    return z;
}
extern "C" int run(const double* start,double h,int N, int cap, double* ev, double* states){
    State y; std::copy_n(start,16,y.begin());
    constexpr double delta=.006;int nc[7]={};
    for(int it=0;it*h<1.5*N+1;it++){
        auto z=rk(y,h,delta);
        if(!std::isfinite(z[1]))return -1;
        for(int i=1;i<=7;i++)if(y[i]<0&&z[i]>=0){
            double dt=-y[i]*h/(z[i]-y[i]);
            for(int j=0;j<3;j++){
                auto a=rk(y,dt,delta);
                dt=std::clamp(dt-a[i]/a[8+i],0.,h);
            }
            int n=nc[i-1]++;
            if(n>=cap)return -2;
            ev[(i-1)*cap+n]=it*h+dt;
            if(i==1){
                auto a=rk(y,dt,delta);a[1]=0;
                std::copy_n(a.begin(),16,states+n*16);
            }
        }
        if(nc[0]>=N)return 0;
        y=z;
    }return -3;
}
