#pragma once
#include "QHolePotential.hpp"
#include "MatterCCZ4RHS.hpp"
#include "ComplexScalarField.hpp"
#include "q253_potential.hpp"

// A homogeneous initial-data kernel usable with GRChombo BoxLoops and ExoZvezda.
// All components are set on the initial slice. Subsequent calls to the matter
// and metric RHS determine the phase velocity and expansion.
class QHoleFLRW {
    double amplitude_, omega_, phase_, H_;
public:
    using Matter = ComplexScalarField<QHolePotential>;
    template<class T> using Vars = typename MatterCCZ4RHS<Matter>::template Vars<T>;

    explicit QHoleFLRW(double alpha, double phase=0., double width=0.) :
        omega_(q253::omega), phase_(phase) {
        if (!std::isfinite(alpha) || alpha<=0. || !std::isfinite(phase) || !(width>=0. && width<1.))
            throw std::invalid_argument("invalid homogeneous initial data");
        const double f=1.5/(1.-omega_*omega_);
        if(width>f-1.)
            throw std::invalid_argument("smoothing reaches the specified circular background");
        amplitude_=std::sqrt(alpha/(4.*std::acos(-1.)))*f;
        H_=std::sqrt(alpha*(omega_*omega_*f*f+q253::potential(f,width).value)/3.);
    }

    template<class T> Vars<T> initial_vars() const {
        Vars<T> v;
        VarsTools::assign(v,0.);
        v.chi=1.; v.lapse=1.; v.K=-3.*H_;
        for(int i=0;i<3;++i) v.h[i][i]=1.;
        v.phi_Re=amplitude_*std::cos(phase_); v.phi_Im=amplitude_*std::sin(phase_);
        v.Pi_Re=omega_*v.phi_Im; v.Pi_Im=-omega_*v.phi_Re;
        return v;
    }
    template<class T> void compute(Cell<T> cell) const {
        cell.store_vars(initial_vars<T>());
    }
};
