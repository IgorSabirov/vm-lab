"""Number-conserving radial pushforwards, per-state occupations and moments."""
from dataclasses import dataclass
from functools import cached_property
from math import gamma, pi
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import brentq
from scipy.special import gammainc, roots_legendre

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from momentum import G, OMEGA, RHO100, ring

@dataclass(frozen=True)
class Distribution:
    family: str
    parameter: float

    @property
    def stretch(self):
        return self.parameter if self.family == "rational" else 1.

    def occupation(self, y):
        v=self.parameter
        if self.family == "gamma":
            return (2/gamma(v))*y**(v-3)*np.exp(-y)*ring(pi*gammainc(v,y))
        r=(y/v)**3
        return (6/v**3)*ring(pi*r/(1+r))/(1+r)**2

    def integration_rule(self, order):
        # Maps (0,1) onto the full positive axis, including the rational tail.
        x,w=roots_legendre(order)
        t=(x+1)/2
        y=self.parameter*t/(1-t)
        weights=w/2*self.parameter/(1-t)**2*y**2*self.occupation(y)
        return y, weights*G/(2*pi**2)

    @cached_property
    def rule(self):
        return self.integration_rule(160)

    def scale(self,mass):
        y,w=self.rule
        target=OMEGA*RHO100
        guess=(target/(mass*w.sum()))**(1/3)
        return guess*brentq(lambda r:(guess*r)**3*(w@np.hypot(mass,guess*r*y))/target-1,
                            .99,1.01,xtol=1.e-15)

    def moments(self,order=160):
        y,w=self.integration_rule(order)
        return np.array([w@y**j*(2*pi**2/G) for j in (0,1,2)])

PROFILES={f"g{s:g}":Distribution("gamma",s) for s in (3,3.5,4,5,6,8)}
PROFILES.update({f"c{c}":Distribution("rational",c) for c in (2,4)})
