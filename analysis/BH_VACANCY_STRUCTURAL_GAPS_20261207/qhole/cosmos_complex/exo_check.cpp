// Instantiate the upstream EMT and KG RHS with the #253 potential.
#include "EMTensor.hpp"
#include "ComplexScalarField.hpp"
#include "QHoleFLRW.hpp"
#include "q253_potential.hpp"
#include <iostream>
#include <stdexcept>
#include <iomanip>
template<class T> struct State {
    Tensor<2,T> h;
    T phi_Re, phi_Im, Pi_Re, Pi_Im, lapse, chi, K;
};

void close(double x, double y) {
    if(!std::isfinite(x) || std::abs(x-y)>1.e-12)
        throw std::runtime_error("ExoZvezda matter mismatch");
}

int main() {
    const double alpha=.1, s=std::sqrt(alpha/(4.*std::acos(-1.)));
    for (double width : {0.,.02}) {
        QHolePotential pot(alpha,width);
        ComplexScalarField<QHolePotential> field(pot);
        using V=simd<double>;
        alignas(64) double lanes[V::simd_len], val[V::simd_len], force[V::simd_len];
        const double samples[]={0.,.72,.99,1.,1.01,1.6};
        for (int offset=0;offset<6;++offset) {
            State<V> v{};
            for(int i=0;i<V::simd_len;++i) lanes[i]=samples[(offset+i)%6]*s;
            v.phi_Re=V::load(lanes); v.phi_Im=0.;
            V vv,ff; pot.compute_potential(vv,ff,v);
            V::store(val,vv); V::store(force,ff);
            for(int i=0;i<V::simd_len;++i) {
                auto ref=q253::potential(std::sqrt(lanes[i]*lanes[i])/s,width);
                close(val[i],s*s*ref.value); close(force[i],ref.force);
            }
        }
        QHoleFLRW initial(alpha,0.,width);
        auto v=initial.initial_vars<double>();
        auto rotated=QHoleFLRW(alpha,.71,width).initial_vars<V>();
        close(rotated.K[0],v.K);
        close(rotated.phi_Im[0],std::sin(.71)*v.phi_Re);
        QHoleFLRW::Vars<double> advec;
        VarsTools::assign(advec,0.);
        State<double> rhs{};
        // Static zero-initialization also clears native Tensor's empty default constructor.
        static const QHoleFLRW::Vars<Tensor<1,double>> d1{};
        static const State<Tensor<2,double>> d2{};
        static const Tensor<3,double> christoffel{};
        close(v.K,-3.*0.1713174939841862);
        auto e=field.compute_emtensor(v,d1,v.h,christoffel);
        field.add_matter_rhs(rhs,v,d1,d2,advec);
        close(2.*e.rho/(s*s),.8804905123506502);
        close(2.*e.S/(3.*s*s),-.6319060855440434);
        close(rhs.phi_Im,-v.Pi_Im); close(rhs.phi_Re,0.);
        close(rhs.Pi_Im,v.K*v.Pi_Im); close(rhs.Pi_Re,q253::omega*q253::omega*v.phi_Re);
        close(2.*(v.phi_Im*v.Pi_Re-v.phi_Re*v.Pi_Im)/(s*s),1.113165196163294);
    }
    std::cout<<"ExoZvezda KG and EMT, scalar and SIMD potential checks passed; lanes="
             <<simd<double>::simd_len<<"\n";
}
