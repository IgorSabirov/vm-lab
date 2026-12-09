#pragma once
#include <algorithm>
#include <cmath>

namespace q253 {
constexpr double omega = 0.22331315034227964;
struct Potential { double value, force; };

// V=f^2-3(f-1)_+. force*Phi is dV/dPhi*, including its regular value at zero.
// The optional C1 hinge is the same scalar smoothing used in #253.
inline Potential potential(double f, double width = 0.) {
    const double z = f-1.;
    double hinge = std::max(0., z);
    double slope = z>0. ? 1. : 0.;
    if (width>0. && std::abs(z)<width) {
        hinge = (z+width)*(z+width)/(4.*width);
        slope = (z+width)/(2.*width);
    }
    return {f*f-3.*hinge, slope==0. ? 1. : 1.-1.5*slope/f};
}
}
