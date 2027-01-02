// Time-periodic linear response, using segment derivatives of the full RK4 map.
#include "engine/dynamics.cpp"
using Extended = std::array<double,26>;
constexpr std::array<double,14> scales = {.001,.001,.005,.7,.7,.7,.012,.012,.06,8.,8.,8.,.7,8.};
constexpr double torque_unit=1e-6;
Extended rates(const Extended& q, double r, double drive) {
    State reference, tested;
    std::copy_n(q.begin(),12,reference.begin());
    std::copy_n(q.begin()+12,12,tested.begin());
    State dr=deriv(reference,r,0);
    auto a=assembly(tested,r);
    a.force[3]+=drive;
    State dy;
    std::copy_n(tested.begin()+6,6,dy.begin());
    solve(a,0,dy.data()+6);
    Extended ret;
    std::copy(dr.begin(),dr.end(),ret.begin());
    std::copy(dy.begin(),dy.end(),ret.begin()+12);
    // Shadow of receiver #1. Its translation follows the tested platform and
    // its yaw follows the reference platform. At zero perturbation it equals #1.
    double angle=q[24], vel=q[25], st=std::sin(angle),ct=std::cos(angle);
    double phi=reference[2], yawvel=reference[8];
    double ex=.5*std::sin(phi)-.86602540378443865*std::cos(phi);
    double ey=-.5*std::cos(phi)-.86602540378443865*std::sin(phi);
    double sign=std::tanh(vel/.05), z=sign*angle;
    double gate=.5*(std::tanh((z+.192)/.05)-std::tanh((z-.273)/.05));
    ret[24]=vel;
    ret[25]=(arm*g*st-d*vel+tau*sign*gate
        -arm*ct*(ex*dy[6]+ey*dy[7]+r*dr[8]))/I +st*ct*yawvel*yawvel;
    return ret;
}
Extended increment(const Extended& x,const Extended& k,double dt) {
    Extended y;
    for(int i=0;i<26;i++) y[i]=x[i]+dt*k[i];
    return y;
}
Extended propagate(Extended v,double radius,int steps,double dt,double left,double right) {
    double slope=(right-left)/steps;
    for(int j=0;j<steps;j++) {
        double l=left+j*slope;
        auto a=rates(v,radius,l);
        auto b=rates(increment(v,a,dt/2),radius,l+.5*slope);
        auto c1=rates(increment(v,b,dt/2),radius,l+.5*slope);
        auto e=rates(increment(v,c1,dt),radius,l+slope);
        for(int i=0;i<26;i++) v[i]+=dt*(a[i]+2*b[i]+2*c1[i]+e[i])/6;
    }
    return v;
}
extern "C" void lift(const double* start,double radius,double period,int panels,int per_panel,
                     double eps,double* coeff,double* history) {
    State reference;std::copy_n(start,12,reference.begin());
    for(int j=0;j<panels;j++){
        std::copy_n(reference.begin(),12,history+12*j);
        Extended base;
        std::copy_n(reference.begin(),12,base.begin());
        std::copy_n(reference.begin(),12,base.begin()+12);
        base[24]=reference[4];base[25]=reference[10];
        for(int col=0;col<16;col++){
            auto plus=base, minus=base;
            if(col<14){plus[12+col]+=scales[col]*eps; minus[12+col]-=scales[col]*eps;}
            double left=(col==14)?torque_unit*eps:0.;
            double right=(col==15)?torque_unit*eps:0.;
            auto p=propagate(plus,radius,per_panel,period/(panels*per_panel),left,right);
            auto m=propagate(minus,radius,per_panel,period/(panels*per_panel),-left,-right);
            for(int i=0;i<14;i++) coeff[(j*14+i)*16+col]=(p[12+i]-m[12+i])/(2*eps*scales[i]);
            if(col==15) std::copy_n(p.begin(),12,reference.begin());
        }
    }
    std::copy_n(reference.begin(),12,history+12*panels);
}
