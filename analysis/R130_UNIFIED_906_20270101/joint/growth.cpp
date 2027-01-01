// One packet of the Druse_Q7_906 growth law, with the six field means supplied
// by the caller. No gate depends on the statistics reported by this adapter.
#include "lattice.hpp"
#include <stdexcept>

namespace {
constexpr int B=32;
inline double sig(double z){ return 1./(1+exp(-z)); }

struct Growth {
    Trial A;
    mt19937_64 rng;
    double scale;

    Growth(int idx,int repeat,double coupling,double speed)
        : A(0,speed,""),rng(8723000ULL+idx+100ULL*repeat),scale(coupling) {}
    double U(){ return double(rng()>>11)*0x1p-53; }

    void advance(const double* q, int mask, int back, double* load, int* obs){
        ++A.step;
        Modes eff{};
        for(int h=0;h<6;h++){
            if(mask>>(h/2)&1)eff[h]=scale*q[h];
            load[h]=0.;
        }
        auto pot=[&](int p){
            if(!mask)return 0.;
            auto &v=A.shape(p);
            return 4*inner_product(v.begin(),v.end(),eff.begin(),0.);
        };
        auto total=[](int* a){ return accumulate(a,a+7,0); };
        const int before=A.n,a0=total(A.a),b0=total(A.b),f0=total(A.f);
        int refl[7]{};
        // Preserve the exact RNG call order and the changing surface order.
        for(int z=0;z<B;z++){
            int g0=int(7*U());
            for(int gg=0;gg<7;gg++){
                int g=(g0+gg)%7;
                auto& surf=A.surface[g];
                double u1=U(),u2=U(),u3=U(),u4=U();
                if(surf.empty())throw logic_error("no open surface");
                Bond b=surf[size_t(u1*surf.size())];
                int p=b.p+nn[b.i];
                assert(A.who(p)<0);
                if(u2<sig(A.coord(p,g)-2-pot(p)))A.add(p,g);
                else{
                    auto &v=A.shape(p);
                    refl[g]++;
                    for(int h=0;h<6;h++)load[h]+=v[h];
                }
                if(surf.empty())throw logic_error("no open surface");
                int r=surf[size_t(u3*surf.size())].p;
                if(A.grid.at(r).anchor)continue;
                double bcost=A.coord(r,g)-2;
                if(u4<sig(pot(r)-bcost))A.dissolve(r,g);
            }
        }
        for(int h=0;h<6;h++)load[h]*=(mask>>(h/2)&1)*back*scale/(B*sqrt(7.));
        obs[0]=A.step;
        obs[1]=A.n;
        obs[2]=0;
        obs[3]=total(refl);
        obs[4]=A.paircount;
        obs[5]=A.first;
        obs[6]=A.atMass;
        obs[7]=total(A.a)-a0;
        obs[8]=total(A.b)-b0;
        obs[9]=total(A.f)-f0;
        if(A.n!=before+obs[7]-obs[8]-obs[9]||obs[7]+obs[3]!=7*B)
            throw logic_error("mass or feed imbalance");
        for(int g=0;g<7;g++){
            auto &S=A.sites[g];
            if(9+A.a[g]-A.b[g]-A.f[g]!=int(S.size()))
                throw logic_error("grain imbalance");
            obs[10+g]=int(S.size());
            obs[17+g]=Ht(*S.rbegin());
            obs[24+g]=refl[g];
            obs[2]=max(obs[2],obs[17+g]);
        }
    }
};
}
extern "C" {
Growth* growth_create(int idx,int repeat,double scale,double speed){
    try {return new Growth(idx,repeat,scale,speed);} catch(...){return nullptr;}
}
void growth_free(Growth* g){delete g;}
int growth_packet(Growth* g,const double* q,int mask,int back,double* load,int* obs){
    try {g->advance(q,mask,back,load,obs);return 0;} catch(...){return -1;}
}
int growth_geometry(const Growth* g,int32_t* out,int n){
    if(n!=g->A.n)return -1;
    for(int k=0;k<7;k++)for(int p:g->A.sites[k]){
        *out++=k; *out++=X(p); *out++=Yc(p); *out++=Ht(p);
    }
    return 0;
}
}
