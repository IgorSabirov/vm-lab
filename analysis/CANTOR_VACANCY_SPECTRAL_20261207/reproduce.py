"""Reproduce the Cantor-vacancy spectral and conditional-state controls.
Python 3 + NumPy. No time evolution or physical parameter fitting.
"""
import json
import platform
import numpy as np


def reduced_check(n, g=np.sqrt(2.0)):
    # a = all first bits, b = all second bits; mismatch q = a XOR b.
    # The uniform bright input selects identical blocks with source q=0.
    d = 1 << n
    ids = np.arange(d)
    H = np.zeros((d, d))
    for j in range(n):
        H[ids, ids ^ (1 << j)] += 3.0 ** (-j)
    src = np.zeros(d)
    src[0] = 1.0
    x = np.linalg.solve(H, src)
    S = float(x @ x)
    p = x**2 / S
    full = p[np.bitwise_xor.outer(ids, ids)] / d
    marg = []
    for j in range(n):
        mask = (ids & (1 << j)) != 0
        marg.extend([float(full[mask, :].sum()), float(full[:, mask].sum())])
    parity = float(p @ np.array([(-1)**int(q).bit_count() for q in ids]))
    sigma = -float(g*g*x[0])
    bright = np.ones(d) / np.sqrt(d)
    dark = bright * np.where(ids & 1, -1.0, 1.0)
    overlap = float(bright @ dark)
    phase_prob_error = float(np.max(np.abs(bright**2-dark**2)))
    eig = np.linalg.eigvalsh(H)
    out = dict(n=n, kept=d, gap=float(np.min(np.abs(eig))),
               gap_formula=(1+3.0**(1-n))/2, compressed_norm=float(abs(H[0,0])),
               zero_dark_dim=d-1, sigma_0=sigma, t_before=abs(2j/(2j-sigma)),
               t_after_limit=0.0, parity_before=parity, parity_after=1.0,
               marginal_error=max(abs(m-.5) for m in marg), S=S,
               I_before=float(g*g*S), I_after_limit=float(4/(g*g)),
               g_eq=(4/S)**.25, I_eq=2*np.sqrt(S),
               phase_overlap=overlap, phase_probability_error=phase_prob_error)
    assert abs(out['gap']-out['gap_formula']) < 1e-12
    assert abs(sigma) < 1e-12 and abs(parity+1) < 1e-12
    assert out['marginal_error'] < 1e-12 and abs(overlap) < 1e-12
    assert phase_prob_error < 1e-12 and out['compressed_norm'] == 0
    return out


def main():
    reduced = [reduced_check(n) for n in range(1, 7)]
    E = np.array([0.0])
    spectral = []
    for n in range(1, 21):
        v = 3.0**(1-n)
        E = np.concatenate((E+v, E-v))
        S = float(np.mean(E**-2))
        gap = float(np.min(np.abs(E)))
        assert abs(gap-(1+3.0**(1-n))/2) < 1e-12
        if n <= 6:
            assert abs(S-reduced[n-1]['S']) < 1e-12
        spectral.append(dict(n=n, kept=2**n, gap=gap, S=S,
                             g_eq=(4/S)**.25, I_eq=2*np.sqrt(S),
                             I_before_fixed_g=2*S, I_after_fixed_g=2.0,
                             zero_dark_dim=2**n-1))
    print(json.dumps(dict(status='ALGEBRA_AND_SPECTRAL_REPRODUCED',
                          python=platform.python_version(), numpy=np.__version__,
                          reduced_checks=reduced, spectral=spectral,
                          phase_control='static algebra only; no pulse evolution',
                          notes='t_after is analytic E->0 limit; dark dimension is analytic'),
                     indent=2, ensure_ascii=False))


if __name__ == '__main__':
    main()
