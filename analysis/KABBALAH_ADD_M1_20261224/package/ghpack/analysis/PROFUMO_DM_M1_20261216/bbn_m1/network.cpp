#include <cmath>
#include <algorithm>
// One table per row: 8 reactants, 8 products, alpha,beta,gamma, 60 T9 and 60 rates.
extern "C" void net(double t,const double*y,double*out,const double*data,int n,const double*R) {
    const double* end=data+n;
    int i=std::clamp(int(std::upper_bound(data,end,t)-data)-1,0,n-2);
    const double r=(t-data[i])/(data[i+1]-data[i]);
    auto val=[&](int k){const double* a=data+n*k+i;return a[0]+r*(a[1]-a[0]);};
    const double T=std::exp(val(1))/(8.617333262145e-2), rho=std::exp(val(2))*1.66053906660e-24;
    std::fill(out,out+8,0.);
    out[1]=val(3)*y[0]-val(4)*y[1]; out[0]=-out[1];
    for(int j=0;j<12;j++,R+=139){
        const double *g=R+19,*v=g+60;
        if(T<g[0]||T>g[59])continue;
        int k=std::clamp(int(std::upper_bound(g,g+60,T)-g)-1,0,58);
        double fw=v[k]+(T-g[k])/(g[k+1]-g[k])*(v[k+1]-v[k]);
        double bw=fw*R[16]*std::pow(T,R[17])*std::exp(R[18]/T);
        auto activity=[&](const double *p){
            double x=1;int mult=0;
            for(int l=0;l<8;l++){
                if(p[l]){x*=y[l];mult++;}
                if(p[l]==2){x*=.5*y[l];mult++;}
            }
            return mult==2?rho*x:x;
        };
        double J=fw*activity(R)-bw*activity(R+8);
        for(int l=0;l<8;l++)out[l]+=(R[l+8]-R[l])*J;
    }
}
