"""Independent quadratures of the isolated Q-ball constraint and Q-hole dilation."""
import json
from math import cosh, exp, pi, sin, sinh, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, minimize_scalar

from evolve import BG, EPS, H, R, W, X

NU = sqrt(0.5-W**2)
HB = sqrt(1-NU**2)
RB = X/HB
FB = EPS/HB**2
OUT = Path("output")


def profile(r):
    if r >= RB:
        f = RB/r * exp(-HB*(r-RB))
        return f, -(HB+1/r)*f
    x = HB*r
    k = (FB-1)*X/sinh(X)
    if x < .001:
        return FB-k*(1+x*x/6+x**4/120), -k*HB*(x/3+x**3/30)
    return FB-k*sinh(x)/x, -k*HB*(cosh(x)/x-sinh(x)/x**2)


def integral(func, a, b):
    return quad(func,a,b,epsabs=5e-10,epsrel=2e-10,limit=200)[0]


def peak(fun, join):
    # Locate the global candidate before local refinement, including the kink.
    rr = np.linspace(.01, 4*join, 401)
    idx = int(np.argmax([fun(r) for r in rr]))
    opt = minimize_scalar(lambda r: -fun(r),bounds=(rr[max(0,idx-1)],rr[min(idx+1,len(rr)-1)]),method="bounded",
                          options=dict(xatol=1e-11))
    return max([(fun(opt.x),opt.x),(fun(join),join)])


def slices(alpha, end=55.):
    # mu = mu0 + nu^2 mu1. F = 1 - alpha mu/r; physical mass = 4 pi mu.
    def rhs(r,y):
        f,df = profile(r)
        pot = f*f-2*EPS*max(f-1,0.)
        return [r*r*(pot+df*df)-alpha*r*df*df*y[0],
                r*r*f*f-alpha*r*df*df*y[1]]
    opts = dict(method="DOP853",rtol=2e-11,atol=1e-12,dense_output=True)
    inner = solve_ivp(rhs,(0,RB),[0.,0.],**opts)
    outer = solve_ivp(rhs,(RB,end),inner.y[:,-1],**opts)
    if not (inner.success and outer.success):
        raise ArithmeticError("mass integration failed")
    def mu(r,nu):
        a,b = (inner.sol(r) if r < RB else outer.sol(r))
        return a+b*nu**2
    def compact(r,nu):
        return alpha*mu(r,nu)/r if r else 0.
    def max_compact(nu):
        return peak(lambda r: compact(r,nu),RB)
    def charge(nu):
        peak_c,rp = max_compact(nu)
        if peak_c >= 1.:
            raise ValueError("no regular areal slice to infinity")
        def integrand(r):
            return 8*pi*nu*r*r*profile(r)[0]**2/sqrt(1-compact(r,nu))
        points = sorted({0.,RB,rp,end})
        return sum(integral(integrand,a,b) for a,b in zip(points,points[1:]))
    def row(nu):
        c,r = max_compact(nu)
        return dict(alpha=alpha,nu=nu,compact=c,r_peak=r,ADM=4*pi*mu(end,nu),Q=charge(nu))
    return max_compact,charge,row


def bound(alpha,nu):
    return slices(alpha)[0](nu)[0]-1


def gravity():
    target = slices(0.)[1](NU)
    rows = []
    for alpha in (.01,.0331,.045,.08):
        p,q,row = slices(alpha)
        if p(NU)[0]<1:
            rows.append(dict(family="fixed_nu",**row(NU)))
        lim = brentq(lambda v:p(v)[0]-1,0.,3.)
        high = lim*.98
        while q(high)<target:
            high = .5*(high+lim)
        v = brentq(lambda v:q(v)-target,0.,high,xtol=1e-13)
        rows.append(dict(family="fixed_Q",**row(v)))
    limits = []
    for nu in (NU,0.):
        alpha = brentq(lambda a:bound(a,nu),.03,.18,xtol=2e-13)
        _,r = slices(alpha)[0](nu)
        f,_ = profile(r)
        check = alpha*r*r*(f*f-2*EPS*max(f-1,0.)+nu*nu*f*f)
        assert abs(check-1)<2e-6
        limits.append(dict(nu=nu,alpha=alpha,r=r,contact_identity=check))
    assert abs(target-2505.42472039)<2e-6
    return dict(R_ball=RB,Q_flat=target,rows=rows,contacts=limits,end=55.)


def vacancy(r):
    x = H*r
    if r<R:
        c = X/sinh(X)
        if x<1e-4:
            return c*(1+x*x/6+x**4/120), c*H*(x/3+x**3/30)
        return c*sinh(x)/x, c*H*(cosh(x)/x-sinh(x)/x**2)
    d = (BG-1)*R/r*exp(X-x)
    return BG-d,(H+1/r)*d


def statics():
    def radial(fn,intervals):
        return sum(integral(lambda r:4*pi*r*r*fn(r),a,b) for a,b in intervals)
    spans = [(0.,R),(R,45.),(45.,120.)]
    G = radial(lambda r:vacancy(r)[1]**2,spans)
    qi = 2*W*radial(lambda r:(vacancy(r)[0]-BG)*(vacancy(r)[0]+BG),spans)
    win = [(50.,65.)]
    def moments(lam):
        def field_weight(r):
            return vacancy(r/lam)[0]**2
        def shell(r):
            return sin(pi*(r-50)/15)**4
        a = radial(lambda r:field_weight(r)*shell(r),win)
        b = radial(lambda r:field_weight(r)*shell(r)**2,win)
        return a,b
    def delta_e(lam):
        a,b = moments(lam)
        return -G*(lam-1)**2*(lam+2)/3 + (qi*(1-lam**3))**2*b/(4*a*a)
    a,b = moments(1.)
    curvature = -2*G+4.5*qi*qi*b/(a*a)
    fd = [(d,(delta_e(1+d)+delta_e(1-d))/d**2) for d in (.01,.001,.0001)]
    assert abs(fd[-1][1]-curvature)<1e-5
    return dict(G=G,Q_exc=qi,K=2*G/3,curvature_fixed_w=-2*G,
                I_effective_shell=a*a/b,curvature_fixed_Q=curvature,finite_differences=fd,
                delta_E_fixed_Q={str(x):delta_e(x) for x in (.97,1.03)})


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    result = {"stationary":statics(),"gravity":gravity()}
    (OUT/"static.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(json.dumps(result))
