#include "inputs/active.cpp"
// Same seven oscillators. A boundary load changes only M and k. c is fixed.
static State deriv(const State &y, double dm, double dk) {
    State a=rates(y,.006);
    double D=mass;
    for(int i=1;i<8;i++)D-=std::pow(arm*std::cos(y[i]),2)/inertia;
    double da=-(dm*a[8]+dk*y[0])/(D+dm);
    a[8]+=da;
    for(int i=1;i<8;i++)a[i+8]-=arm*std::cos(y[i])*da/inertia;
    return a;
}
static State rk(State y,double dt,double dm,double dk) {
    State a=deriv(y,dm,dk),b=deriv(shift(y,a,dt/2),dm,dk);
    State d=deriv(shift(y,b,dt/2),dm,dk),e=deriv(shift(y,d,dt),dm,dk);
    for(int i=0;i<16;i++)y[i]+=dt/6*(a[i]+2*b[i]+2*d[i]+e[i]);
    return y;
}
extern "C" double run(double *ptr,double dm,double dk,double dt,double horizon,int number,double* grid){
    State y;std::copy_n(ptr,16,y.begin());
    double t=0;
    for(int i=0;i<number;i++){
        double target=horizon*(i+1)/number;
        while(t<target){
            double v=std::abs(y[9]);
            for(int l=10;l<16;l++) v=std::min(v,std::abs(y[l]));
            double h=std::min(target-t,(v<.65?dt/12:dt));
            State z=rk(y,h,dm,dk);
            if(number==1 && y[1]<0 && z[1]>=0){
                double r=h*(-y[1])/(z[1]-y[1]);
                for(int k=0;k<4;k++){
                    z=rk(y,r,dm,dk);
                    if(std::abs(z[1])<1e-15)break;
                    r-=z[1]/z[9];
                }
                z[1]=0.;
                std::copy_n(z.begin(),16,grid);
                return t+r;
            }
            t+=h;y=z;
        }
        std::copy_n(y.begin(),16,grid+16*i);
    }
    return t;
}
