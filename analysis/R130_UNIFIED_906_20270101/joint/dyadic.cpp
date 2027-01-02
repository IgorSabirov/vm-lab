// New implementation for the 256-atom probe only. Use one arithmetic path
// for all pairs, independent of where the skin list was last rebuilt.
#ifdef LONGVEC
#undef LONGVEC
#endif
#include "dynamics.cpp"
#include <cfenv>
extern "C" int advance_dyadic(double L,double* x,double* v,int sign,int rate,int bits){
    if (std::fegetround()!=FE_TONEAREST || (sign!=1 && sign!=-1) ||
        bits<16 || bits>48 || rate<8 || rate%8 || !(L>2*(rc+skin)))return 1;
    const double scale=std::ldexp(1.,bits);
    const double step=sign/double(rate);
    auto add=[&](double &u,double delta){
        double i=u*scale,j=std::nearbyint(delta*scale);
        // Keep integer additions exact. Check before adding. No saturation.
        if (!(i==std::nearbyint(i) && std::abs(i)<0x1p52 &&
              std::abs(j)<0x1p52 && std::abs(i+j)<0x1p52))return false;
        u=(i+j)/scale;
        return true;
    };
    System p(L);
    p.force(x);
    for(int t=0;t<rate/8;++t){
        for(int k=0;k<D;++k){
            if (!add(v[k],.5*step*p.acc[k]) || !add(x[k],step*v[k])) return 2;
        }
        p.force(x);
        for(int k=0;k<D;++k) if (!add(v[k],.5*step*p.acc[k]))return 3;
    }
    return 0;
}
