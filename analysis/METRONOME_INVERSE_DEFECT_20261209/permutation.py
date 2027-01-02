"""Finite-time colored-noise control, matching the earlier run."""
import numpy as np

rng = np.random.default_rng(20261209)
pairs = 2400
n = 2 * pairs
dt, tau, sigma = 0.005, 0.2, 0.5
decay = np.exp(-dt/tau)
noise_scale = np.sqrt(1-decay**2)

def log_distance(p, q):
    return np.log(np.maximum(abs(np.sin((p-q)/2)), 1e-300))

def advance(phi, y, z, noise):
    vel = sigma*(np.cos(phi)*y + np.sin(phi)*z)
    mid = phi + 0.5*(dt*vel + noise)
    return phi + dt*sigma*(np.cos(mid)*y + np.sin(mid)*z) + noise

for private in (0., 0.5):
    yi, zi = rng.normal(size=(2,n))
    first = rng.uniform(0, 2*np.pi, n)
    sec = first + rng.uniform(0.4, 2.5, n)
    ctrl = sec.copy()
    initial = log_distance(first, sec)
    for _ in range(round(6/dt)):
        y1 = decay*yi + noise_scale*rng.normal(size=n)
        z1 = decay*zi + noise_scale*rng.normal(size=n)
        y, z = (yi+y1)/2, (zi+z1)/2
        yi, zi = y1, z1
        e1, e2 = private*np.sqrt(dt)*rng.normal(size=(2,n))
        first = advance(first, y, z, e1)
        sec = advance(sec, y, z, e2)
        ctrl = advance(ctrl, np.roll(y,pairs), np.roll(z,pairs), e2)
    same, permuted = log_distance(first,sec), log_distance(first,ctrl)
    diff = (same-permuted).reshape(2,pairs).mean(axis=0)
    print(private, 'common',np.mean(same-initial), 'permuted',np.mean(permuted-initial),
          'difference',diff.mean(), 'paired SE',diff.std(ddof=1)/np.sqrt(pairs))
