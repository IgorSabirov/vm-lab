#include "dual.hpp"
#include <vector>
const double sc[12]={.001,.001,.005,.7,.7,.7,.012,.012,.06,8.,8.,8.};
extern "C" void fundamental(const double* initial,double r,double T,int samples,int steps_per_sample,
                             double* states,double* fundamental,double* inputs){
    using namespace ad;
    for(int col=0;col<12;col++){
        DState y;
        for(int i=0;i<12;i++) y[i]=Dual(initial[i],i==col?sc[i]:0.);
        for(int j=0;j<=samples*steps_per_sample;j++){
            if(j%steps_per_sample==0){
                int k=j/steps_per_sample;
                State nominal;
                for(int i=0;i<12;i++){
                    nominal[i]=y[i].x;
                    fundamental[k*144+12*i+col]=y[i].v/sc[i];
                    if(col==0) states[k*12+i]=y[i].x;
                }
                if(col==0){
                    for(int ch=0;ch<3;ch++){
                        auto mat=::assembly(nominal,r);
                        std::fill_n(mat.force,6,0.);
                        mat.force[3+ch]=1e-6;
                        double dv[6];::solve(mat,0,dv);
                        for(int i=0;i<6;i++) inputs[k*18+i*3+ch]=dv[i]/sc[6+i];
                    }
                }
            }
            if(j==samples*steps_per_sample) break;
            int sub=std::min({std::abs(y[9].x),std::abs(y[10].x),std::abs(y[11].x)})<.32?16:1;
            double dt=T/(samples*steps_per_sample*sub);
            for(int h=0;h<sub;h++){
                auto a=rates(y,r,0,0,0),b=rates(add(y,a,dt/2),r,0,0,0);
                auto c=rates(add(y,b,dt/2),r,0,0,0),e=rates(add(y,c,dt),r,0,0,0);
                for(int i=0;i<12;i++) y[i]+=dt/6*(a[i]+2*b[i]+2*c[i]+e[i]);
            }
        }
    }
}
