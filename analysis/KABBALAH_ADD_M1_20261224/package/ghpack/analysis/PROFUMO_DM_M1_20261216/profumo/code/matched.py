"""One common observable + an independent readout. No logs required."""
from sensitivity import bracketed_root
from math import isfinite

def match_first(model, candidates, bracket, target, ytol, xtol=1e-13):
    """model(a,b) returns (primary, secondary). For each a choose b on a
    user-supplied continuous branch bracket(a) that matches primary to target.
    The second observable is read only after matching. Discontinuities can
    invalidate bisection. Always check the residual. Supply units externally.
    """
    for a in candidates:
        lo,hi=bracket(a)
        b=bracketed_root(lambda b:model(a,b)[0]-target, lo, hi, tol=xtol)
        p,s=model(a,b)
        if not (isfinite(s) and isfinite(p) and abs(p-target)<=ytol):
            raise ArithmeticError('failed calibration or missing secondary value')
        yield dict(a=a,b=b,primary=p,residual=p-target,secondary=s)

def innovation2(delta, cov):
    """D^2 for two correlated contrasts = first term + conditional gain.
    cov is the known positive-definite covariance OF THE CONTRAST.
    Use measurement errors in consistent units. This is not a p-value.
    """
    u,v=delta
    (a,c),(b,d)=cov
    if not all(map(isfinite,(a,b,c,d,u,v))) or b!=c or a<=0 or d<=b*b/a:
        raise ValueError('symmetric positive definite covariance required')
    start=u*u/a
    gain=(v-b*u/a)**2/(d-b*b/a)
    return start,gain,start+gain
