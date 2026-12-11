// The generated header contains the original force law evaluated in binary128.
#include <quadmath.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include "quad.inc"

using Real = __float128;

State evolve(State state, Real radius, Real dt, int steps) {
    for (int k = 0; k < steps; ++k) {
        State a = deriv(state, radius, 0);
        State b = deriv(shift(state, a, dt/2), radius, 0);
        State d = deriv(shift(state, b, dt/2), radius, 0);
        State e = deriv(shift(state, d, dt), radius, 0);
        for (int i = 0; i < 12; ++i)
            state[i] += dt/6 * (a[i]+2*b[i]+2*d[i]+e[i]);
    }
    return state;
}

// Three Gaussian quadrature points, weighted 1/6, 2/3, 1/6.
// Differences from the common preparation are taken before any cast to binary64.
extern "C" void direct(const double* initial, double rad, double kick_rms, double lag,
                       int steps, double* results) {
    State base{};
    std::copy(initial,initial+12,base.begin());
    System matrix=assembly(base,rad);
    for (int j=0; j<6; ++j) matrix.force[j]=(j==3)?1:0;
    Real kick_velocity[6];
    solve(matrix,0,kick_velocity);
    const Real dt=Real(lag)/steps;
    State central=evolve(base,rad,dt,steps);
    Real dx[2],dv[2];
    for(int side=0;side<2;++side){
        State branch=base;
        Real impulse=(side==0 ? -1 : 1)*sqrtq(Real(3))*Real(kick_rms);
        for(int j=0;j<6;++j) branch[6+j]+=kick_velocity[j]*impulse;
        dv[side]=branch[9]-base[9];
        branch=evolve(branch,rad,dt,steps);
        dx[side]=branch[3]-central[3];
    }
    auto rms=[](const Real* v){
        Real mean=(v[0]+v[1])/6;
        return sqrtq((v[0]*v[0]+v[1]*v[1])/6-mean*mean);
    };
    results[0]=double(rms(dv)); results[1]=double(rms(dx));
}
