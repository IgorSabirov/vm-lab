"""External measurements on independent ring histories. Not imported by Joint."""
from collections import defaultdict
import math
import numpy as np
from .wave import Wave, _over, _weights

MASKS = (10, 15, 58, 63)


def _check(distribution):
    norm = sum(distribution.values())
    if (not np.all(np.isfinite(norm)) or np.any(np.abs(norm - 1) > 1e-8)
            or any(np.any(p < -1e-8) for p in distribution.values())):
        raise ArithmeticError("invalid length distribution")
    return distribution


def lengths(wave):
    """Trace out the oscillator and any joint Q7 amplitudes on one live wave."""
    groups = defaultdict(list)
    for (n, _, _, _), p in _weights(wave.z):
        groups[len(n)].append(p)
    return _check({n: math.fsum(p) for n, p in sorted(groups.items())})


def _batch_lengths(z, shape):
    # The array index labels independent experiments, not tensor components.
    # Trace the oscillator within each discrete + mechanical sector only.
    groups = defaultdict(list)
    for (n, b, w, i, f), a in z.items():
        groups[n, b, w, i].append((f, a))
    result = {}
    for (n, _, _, _), states in groups.items():
        L = len(n)
        if L not in result:
            result[L] = np.zeros(math.prod(shape))
        p = result[L]
        for j, (f, a) in enumerate(states):
            p += np.abs(a) ** 2
            for k in range(j):
                h, b = states[k]
                p += 2 * (a.conj() * b * _over(f, h)).real
    return _check({n: p.reshape(shape) if shape else float(p[0])
                   for n, p in sorted(result.items())})


def _real(a):
    if np.iscomplexobj(a):
        raise ValueError("expected real data")
    x = np.asarray(a, dtype=float)
    if not np.all(np.isfinite(x)):
        raise ValueError("expected finite values")
    return x


def replay(theta, sign, *, upper="221", lower="813", **ring):
    """Replay scalar angles (..., steps) in recorded order. Return {length: mass}.

    theta excludes the time sign, and may include a signed coupling.
    No source trajectory or comparator is attached to the receiving Wave.
    """
    x = _real(theta)
    if x.ndim < 1 or 0 in x.shape[:-1]:
        raise ValueError("expected nonempty batch with final time axis")
    if sign not in (-1, 1):
        raise ValueError("sign must be +1 or -1")
    if "vector" in ring:
        raise ValueError("replay expects scalar mean-field histories")
    shape = x.shape[:-1]
    batch = math.prod(shape)
    r = Wave(upper, lower, vector=np.ones(batch, dtype=complex), **ring)
    try:
        for angle in x.reshape(batch, x.shape[-1]).T:
            if sign == 1:
                r.tick(1)
            r.phase(sign * angle)
            if sign == -1:
                r.tick(-1)
        return _batch_lengths(r.z, shape)
    finally:
        r.close()


def interaction(W):
    """Mixed finite difference along the last axis, ordered as MASKS."""
    w = _real(W)
    if w.shape[-1:] != (4,):
        raise ValueError("expected four weights ordered 10,15,58,63")
    v = (w[..., 3] - w[..., 1]) - (w[..., 2] - w[..., 0])
    return float(v) if not v.ndim else v


def decompose(q, g, sign, *, k_rq=.5, k_rd=.5, length=4, upper="221", lower="813", **ring):
    """Attribute a closed mean-field response using two signal substitution orders.

    q and g have identical shape (..., 4, steps) ordered as MASKS. Each row
    records the actual Q7 occupation and pair contact before the same pulse.
    """
    q, g = _real(q), _real(g)
    if q.shape != g.shape or q.ndim < 2 or q.shape[-2] != 4:
        raise ValueError("expected matched histories (..., 4, steps)")
    if not isinstance(length, (int, np.integer)) or length < 1:
        raise ValueError("expected a positive target length")
    if any(not np.isscalar(k) or not math.isfinite(k) for k in (k_rq, k_rd)):
        raise ValueError("expected finite scalar couplings")
    a, b = k_rq * q, k_rd * g
    qa = a[..., 1, :] + a[..., 2, :] - a[..., 0, :]
    ga = b[..., 1, :] + b[..., 2, :] - b[..., 0, :]
    # Extra histories replace the last mask only, leaving the other three fixed.
    probes = np.stack((qa + ga, a[..., 3, :] + ga, qa + b[..., 3, :]), axis=-2)
    theta = np.concatenate((a + b, probes), axis=-2)
    dist = replay(theta, sign, upper=upper, lower=lower, **ring)
    weights = dist.get(length, np.zeros(theta.shape[:-1]))
    W = weights[..., :4]
    both, neither, only_q, only_d = np.moveaxis(weights[..., 3:], -1, 0)
    y = dict(I=interaction(W),
             read=(neither - W[..., 1]) - (W[..., 2] - W[..., 0]),
             via_Q=.5 * ((only_q - neither) + (both - only_d)),
             via_D=.5 * ((only_d - neither) + (both - only_q)))
    if q.ndim == 2:
        y = {k: float(v) for k, v in y.items()}
    return dict(W=W, **y)


def rank(values, site=0, tol=1e-9):
    """Compare every empty/occupied pair across a labelled set of Q7 words."""
    if isinstance(site, bool) or not isinstance(site, (int, np.integer)) or not 0 <= site < 7:
        raise ValueError("site must be a zero-based Q7 address")
    if not math.isfinite(tol) or tol < 0:
        raise ValueError("invalid tolerance")
    groups = ([], [])
    for w, v in values.items():
        if (not isinstance(w, str) or len(w) != 3 or w != "".join(sorted(set(w)))
                or not set(w) <= set("1234567")):
            raise ValueError("expected a canonical Q7 word such as '246'")
        if not math.isfinite(v):
            raise ValueError("nonfinite response")
        groups[int(str(site + 1) in w)].append(float(v))
    empty, occupied = groups
    if not empty or not occupied:
        raise ValueError("both contact classes are required")
    diff = np.subtract.outer(empty, occupied)
    pairs = int(np.count_nonzero(diff > tol))
    inverse = int(np.count_nonzero(diff < -tol))
    ties = diff.size - pairs - inverse
    if pairs == diff.size:
        status = "empty_above"
    elif inverse == diff.size:
        status = "occupied_above"
    else:
        status = "overlap" if pairs and inverse else "ties"
    return dict(status=status, gap=float(diff.min()), reverse=float(-diff.max()),
                pairs=pairs, inverse=inverse, ties=ties, total=diff.size)
