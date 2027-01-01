#include "active.cpp"
// A 12-stage DOP853 integrator using the SciPy coefficient arrays.
// Here rates are evaluated from the same mechanical equations using
// bare accelerations of the pendula followed by the constraint on the board.
static State rhs(const State &u,double d){
    State v{}; double f=-mass*(grav*u[0]/.35+.047*u[8]),m=mass;
    double b[8]={};
    for(int i=1;i<=7;i++){
        double q=u[i],w=u[i+8],s=std::sin(q),r=std::tanh(20*w);
        double g=i==1 ? 1 : (i<=4 ? 1+d : 1-d);
        b[i]=arm*std::cos(q)/inertia;
        v[i]=w;
        v[i+8]=(arm*grav*g*g*s+torque*.5*r*(std::tanh(20*q*r+3.84)-std::tanh(20*q*r-5.46))-drag*w)/inertia;
        f+=arm*s*w*w-inertia*b[i]*v[i+8];m-=inertia*b[i]*b[i];
    }
    v[0]=u[8]; v[8]=f/m;
    for(int i=1;i<=7;i++)v[i+8]-=v[8]*b[i];
    return v;
}
struct Solver{
    const double *A,*B,*E,*D;
    double delta,rtol;
    double step(const State &y,double h,State &out,bool estimate=true)const{
        State ks[12];ks[0]=rhs(y,delta);
        for(int i=1;i<=12;++i){
            const auto *a=i==12 ? B : A+12*i;
            State t{};
            for(int j=0;j<i;++j) if(a[j]!=0)for(int l=0;l<16;l++)t[l]+=a[j]*ks[j][l];
            for(int l=0;l<16;l++)t[l]=y[l]+h*t[l];
            if(i==12)out=t;else ks[i]=rhs(t,delta);
        }
        if(!estimate)return 0;
        double e=0,d=0;
        for(int l=0;l<16;l++){
            double a=0,b=0;
            for(int j=0;j<12;j++){a+=ks[j][l]*E[j];b+=ks[j][l]*D[j];}
            double sc=rtol*(std::max(std::abs(y[l]),std::abs(out[l]))+0.01);
            e+=(a/sc)*(a/sc);d+=(b/sc)*(b/sc);
        }
        return e==0?0:h*e/std::sqrt((e+0.01*d)*16.);
    }
    double locate(const State &y,const State &z,int i,double h,State &r)const{
        double dt=h*(-y[i])/(z[i]-y[i]);
        for(int k=0;k<4;k++){
            step(y,dt,r,false);
            double diff=r[i]/r[8+i];
            if(std::abs(diff)<1.e-16)break;
            dt=std::clamp(dt-diff,0.,h);
        }
        return dt;
    }
};
extern "C" int adaptive(int size,const double *x,double delta,double tol,double hmax,int n,int action,
                     int cap, double *out, double* v,const double* coeff){
    const Solver S={coeff,coeff+144,coeff+156,coeff+168,delta,tol};
    int fail=0;
    #pragma omp parallel for reduction(+:fail) schedule(dynamic,2)
    for(int row=0;row<size;++row){
        State y{};for(int i=0;i<7;i++)y[9+i]=x[7*row+i];
        double t=0,h=hmax;
        int c[8]={};bool fired=false,bad=false;
        while(c[1]<n && t<2*(n+1) && !bad){
            // Guard the short escapement transient around every angular reversal.
            double slow=std::abs(y[9]);
            for(int j=10;j<16;++j)slow=std::min(slow,std::abs(y[j]));
            double limit=(tol<1.e-12 ? 2.5e-6+slow/1000. : 1.e-5+slow/500.);
            h=std::min(h,limit);
            State z{},r{};
            const double err=S.step(y,h,z);
            double hnext=std::min(hmax,h*std::clamp(.9*std::pow(err,-.125),.2,5.));
            if(!std::isfinite(err)||hnext<1.e-10){bad=true;break;}
            if(err>1){h=hnext;continue;}
            const bool fire=action && !fired && c[1]+1==action && y[1]<0 && z[1]>=0;
            if(fire){
                h=S.locate(y,z,1,h,r);
                z=r;z[1]=0;
            }
            for(int i=1;i<=7;i++)if(y[i]<0 && z[i]>=0){
                if(c[i]>=cap){bad=true;break;}
                double dt=S.locate(y,z,i,h,r);
                out[(row*7+i-1)*cap+c[i]]=t+dt;
                if(i==1)v[row*n+c[i]]=r[9];
                c[i]++;
            }
            if(fire){
                if(z[5]!=z[6])bad=true;
                z[13]+=.35;z[14]-=.35;fired=true;
            }
            t+=h;y=z;h=hnext;
        }
        fail+=bad || c[1]!=n || (action && !fired);
    }
    return fail;
}
