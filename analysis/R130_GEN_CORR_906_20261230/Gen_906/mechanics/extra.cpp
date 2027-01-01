#include "mechanics.cpp"
#include <array>
#include <vector>
#include <cstring>
extern "C" void check(double* initial, double* p, double h, int block, int count,
                     double sigma, unsigned seed, double* result) {
    std::mt19937 rng(seed); std::normal_distribution<double> normal(0,1);
    std::vector<std::array<double,2>> tape(count);
    for(auto& row:tape)for(double& v:row)v=sigma*normal(rng);
    double y[6],r[6],z[6]; memcpy(y,initial,sizeof(y));
    result[0]=count*.25; result[1]=0;result[2]=0;
    for(int j=0;j<count;++j){
        for(int k=0;k<block;++k) {
            step(y,p,tape[j].data(),-h);
            for(int i=0;i<6;++i) if(!std::isfinite(y[i]) || (i>0 && std::abs(y[i])>((i==2||i==3)?M_PI:10.))) {
                result[0]=(j*block+k+1)*h;result[1]=i+1;goto blocks;
            }
        }
    }
blocks:
    memcpy(y,initial,sizeof(y));
    for(int j=0;j<count;j+=20){
        memcpy(z,y,sizeof(z));
        for(int l=j;l<j+20;++l) for(int k=0;k<block;++k)step(y,p,tape[l].data(),h);
        memcpy(r,y,sizeof(r));
        for(int l=j+19;l>=j;--l)for(int k=0;k<block;++k)step(r,p,tape[l].data(),-h);
        for(int i=0;i<6;++i) result[2]=std::max(result[2],std::abs(z[i]-r[i]));
    }
}
