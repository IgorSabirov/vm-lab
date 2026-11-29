"""Reproduce the uploaded rectangle rule and compare with trapezoidal integration."""
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid, trapezoid
from scipy.optimize import brentq


def bump(v, a, b, signed):
    x = np.clip((v - a) / (b - a), 0., 1.)
    w = np.where((v > a) & (v < b), np.sin(np.pi * x) ** 2, 0.)
    return w * np.sin(2 * np.pi * x) if signed else w


def primitive(values, v, rule):
    if rule == "source":
        return np.cumsum(values) * (v[1] - v[0])
    return cumulative_trapezoid(values, v, initial=0.)


def observables(v, raw, target, rule):
    energy = primitive(v * raw**2 / 4, v, rule)[-1]
    w = raw * math.sqrt(target / energy)
    xi = primitive(v * w**2 / 4, v, rule)
    u = primitive(np.exp(xi), v, rule)[-1]
    return w, xi, u


def sweep(v, signed, rule):
    a = bump(v, .10, .20, signed)
    b = bump(v, .70, .80, signed)
    rows = []
    for target in (.00140625, .5, 1., 2.):
        wa, xa, ua = observables(v, a, target, rule)
        wb, xb, ub = observables(v, b, target, rule)
        za, zb = trapezoid(wa, v), trapezoid(wb, v)
        assert np.min(xa-xb) > -1e-11 and ua > ub
        assert max(abs(xa[-1]-target), abs(xb[-1]-target)) < 1e-11
        if signed:
            assert max(abs(za), abs(zb)) < 1e-12
        else:
            assert za > zb > 0.
        rows.append(dict(target=target, U_early=ua, U_late=ub, difference=ua-ub,
                         z_early=za, z_late=zb))
    return rows


def match(v, signed, rule):
    a = bump(v, .10, .22, signed)
    b = bump(v, .12, .18, signed)
    c = bump(v, .20, .26, signed)
    wa, xa, ua = observables(v, a, 1, rule)

    def residual(r):
        return observables(v, b+r*c, 1, rule)[2] - ua

    lo, hi = .1, .5
    bracket = [residual(lo), residual(hi)]
    assert bracket[0]*bracket[1] < 0
    r = brentq(residual, lo, hi, xtol=2e-14)
    wc, xc, uc = observables(v, b+r*c, 1, rule)
    za, zc = trapezoid(wa, v), trapezoid(wc, v)
    assert max(abs(ua-uc), abs(xa[-1]-1), abs(xc[-1]-1)) < 1e-11
    assert all(w[0] == w[-1] == 0 for w in (wa, wc))
    assert np.max(abs(xa-xc)) > .29
    if signed:
        assert max(abs(za), abs(zc)) < 1e-12
    else:
        assert abs(za-zc) > .15
    return dict(ratio=r, bracket_U_minus_reference=bracket, U=[ua,uc], xi_end=[xa[-1],xc[-1]],
                z_end=[za,zc], max_delta_xi=np.max(abs(xa-xc)),
                xi_probes={str(t): [np.interp(t,v,xa),np.interp(t,v,xc)] for t in (.12,.15,.18,.21,.25,.30)},
                L2_distance=math.sqrt(trapezoid((wa-wc)**2, v)))


def exact_controls():
    # Complete signed rows and their total variation, with nontrivial area band.
    p = Fraction(1, 3)
    for w in (0, 1, Fraction(2, 7), 10):
        row = [w*p*(1-p), -w*(1-p)*p]
        assert sum(row) == 0 and sum(map(abs,row)) == 2*p*(1-p)*w
    # Finite cyclic Haar multiplication: each coarse product has |G| preimages.
    for m in (2, 3, 7, 12):
        counts = [0]*m
        for i in range(m):
            for j in range(m):
                counts[(i+j)%m] += 1
        assert counts == [m]*m
    coeff = [8*g*(1-g) for g in (Fraction(1,4),Fraction(1,2))]
    assert coeff == [Fraction(3,2),2]
    return dict(half_cap=str(Fraction(1,2)**7/2), # b^3 (1-b)^4 / 2
                required_shear_coefficients=[str(c) for c in coeff],
                eta_correlator={str(t):1/math.cosh(t/2)**2 for t in (0,.5,1,2)},
                signed_cut="complete rows and variation exact over rationals",
                haar_counts="uniform for cyclic groups of orders 2,3,7,12")


def main():
    out = {"exact":exact_controls(), "grids":[]}
    for n,rule in [(400001,"source"), (50001,"trapezoid"), (100001,"trapezoid"), (200001,"trapezoid")]:
        v = np.linspace(0,1,n)
        out["grids"].append(dict(n=n,rule=rule,
            early_late={key:sweep(v,signed,rule) for key,signed in [("positive",False),("signed",True)]},
            equal_clock={key:match(v,signed,rule) for key,signed in [("positive",False),("signed",True)]}))
    assert out["exact"]["half_cap"] == "1/256"
    assert abs(out["grids"][0]["equal_clock"]["signed"]["ratio"] - .324887689) < 1e-8
    out["status"]="PASS"
    print(json.dumps(out,indent=2))


if __name__ == "__main__":
    main()
