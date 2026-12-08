#pragma once
#include "simd.hpp"
#include <cmath>
#include <stdexcept>

// Potential for ExoZvezda's ComplexScalarField<potential_t>, G_Newton=1.
// The donor adds V_exo/2 to rho and +dV_du*chi_i to its minus-normal Pi RHS.
class QHolePotential {
    double scale_, width_;
public:
    explicit QHolePotential(double coupling, double width=0.) :
        scale_(std::sqrt(coupling/(4.*std::acos(-1.)))), width_(width) {
        if (!std::isfinite(coupling) || coupling<=0. || !(width>=0. && width<1.))
            throw std::invalid_argument("positive coupling and 0 <= width < 1 required");
    }

    template <class T, template <typename> class Vars>
    void compute_potential(T& value, T& force, const Vars<T>& v) const {
        using std::sqrt;
        const T f=sqrt(v.phi_Re*v.phi_Re+v.phi_Im*v.phi_Im)/scale_;
        const T z=f-1., zero=0., one=1.;
        T hinge=simd_max(z,zero);
        T slope=simd_conditional(simd_compare_gt(z,zero),one,zero);
        if (width_>0.) {
            const T inside=simd_min(simd_max(z+width_,zero),T(2.*width_));
            hinge=inside*inside/(4.*width_)+simd_max(z-width_,zero);
            slope=inside/(2.*width_);
        }
        value=scale_*scale_*(f*f-3.*hinge);
        // Inactive vector lanes must also be safe at the field origin.
        const T denom=simd_conditional(simd_compare_gt(f,zero), f, one);
        force=one-1.5*slope/denom;
    }
};
