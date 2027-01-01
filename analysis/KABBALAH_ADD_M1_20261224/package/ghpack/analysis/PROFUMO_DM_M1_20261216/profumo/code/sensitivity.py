"""Small independent toolkit. Smooth log-derivatives, signed outputs, bisection. No dependencies."""
from math import exp, log, hypot, isfinite

def derivative(fn, x, h=1e-4, *, log_input=True):
    """Gradient of a scalar output. Use log_input=False near zero input.
    x is a sequence. fn takes positional args. Sign of each derivative is preserved.
    """
    if h <= 0 or not isfinite(h) or not x or not all(map(isfinite, x)):
        raise ValueError('finite inputs and a positive step required')
    if log_input and min(x) <= 0:
        raise ValueError('logarithmic input coordinates require x > 0')
    out = []
    for i, v in enumerate(x):
        def at(t):
            y = list(x)
            y[i] = v*exp(t) if log_input else v+t
            return fn(*y)
        d = (at(h)-at(-h))/(2*h)
        if not isfinite(d):
            raise ArithmeticError('nonfinite derivative')
        out.append(d)
    return tuple(out)

def summary(g):
    bg = max(map(abs, g))
    return bg, hypot(*g), log(2)/bg if bg > 0 else None  # linearized log half-width

def bg_sr(positive_fn, x, h=1e-4):
    """For positive observables only. For signed data use derivative directly."""
    if not positive_fn(*x) > 0:
        raise ValueError('nonpositive observable')
    g = derivative(lambda *z: log(positive_fn(*z)), x, h)
    return g, summary(g)

def bracketed_root(f, left, right, tol=1e-13):
    """Bisection, for a continuous sign-changing residual."""
    a, b = f(left), f(right)
    if not (isfinite(a) and isfinite(b) and left < right and tol > 0):
        raise ValueError('invalid bracket')
    if a == 0: return left
    if b == 0: return right
    if (a > 0) == (b > 0): raise ValueError('no sign change')
    for _ in range(120):
        mid = (left + right) / 2
        if right-left < tol: return mid
        c = f(mid)
        if not isfinite(c): raise ArithmeticError('nonfinite residual')
        if c == 0: return mid
        if (a > 0) == (c > 0): left, a = mid, c
        else: right, b = mid, c
    raise ArithmeticError('unresolved root')
