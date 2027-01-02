"""Finite druse in a closed particle bath. Drivers only see positions and momenta."""
import ctypes as ct
from functools import lru_cache
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist

from .packing import look

HERE = Path(__file__).resolve().parent
CORE, GAS = 79, 64
N = CORE + GAS
_SEEDS = np.loadtxt(HERE / 'seed.csv', delimiter=',').reshape(4, CORE, 3)
_SEEDS.setflags(write=False)


@lru_cache(maxsize=1)
def _lib():
    with tempfile.TemporaryDirectory(prefix='druse906-') as tmp:
        target = Path(tmp) / 'lj.so'
        subprocess.run([os.environ.get('CXX', 'g++'), '-O3', '-std=c++17',
                        '-march=native', '-ffp-contract=off', '-fno-math-errno',
                        '-shared', '-fPIC', str(HERE / 'lj.cpp'), '-o', str(target)],
                       check=True)
        lib = ct.CDLL(str(target))
    p = np.ctypeslib.ndpointer(dtype=np.float64, flags='C_CONTIGUOUS')
    i, d = ct.c_int, ct.c_double
    lib.run_lj.argtypes = [i,p,p,d,i,i,i,i,d,d,p,p,p]
    lib.run_lj.restype = i
    return lib


def _temp(x, v, t):
    """contact/start.py. Subtract translation and rigid rotation, then rescale."""
    c = x - x.mean(0)
    v = v - v.mean(0)
    M = c.T @ c
    v -= np.cross(np.linalg.solve(M.trace()*np.eye(3)-M, np.cross(c,v).sum(0)), c)
    return v*np.sqrt(t*(3*len(v)-3)/(v*v).sum())


def potential(x):
    i,j = cKDTree(x).query_pairs(2.30, output_type='ndarray').T
    r = np.linalg.norm(x[i]-x[j], axis=1)
    a = 2.3
    return float(np.sum(4*(r**-12-r**-6)-4*(a**-12-a**-6)-(r-a)*24*(a**-7-2*a**-13)))


def energy(z):
    x,v = z
    return potential(x) + .5*float((v*v).sum())


def _gas(rng, num, rin=4.15):
    """contact/experiment.py. Identical sampler; finite inventory set before launch."""
    ro = (rin**3 + 3*num/(4*np.pi*.164))**(1/3)
    p = rng.uniform(-ro,ro,(80000,3))
    r = np.linalg.norm(p,axis=1)
    p = p[(r < ro) & (r > rin)]
    tree = cKDTree(p)
    mask = np.ones(len(p),bool)
    ids = []
    for i,x in enumerate(p):
        if mask[i]:
            ids.append(i)
            mask[tree.query_ball_point(x,1.04)] = False
            if len(ids) == num:
                break
    if len(ids) != num:
        raise ValueError('Cannot place the requested shell')
    g = p[ids]
    return g, _temp(g, rng.normal(size=g.shape), .25)


@lru_cache(maxsize=32)
def _initial(seed, gas, orientation):
    if (not isinstance(seed,(int,np.integer)) or seed < 0 or
            not isinstance(gas,(int,np.integer)) or not 4 <= gas <= 1450 or
            orientation not in range(4)):
        raise ValueError('Expected a nonnegative seed, 4..1450 atoms and orientation 0..3')
    rng = np.random.default_rng([3112906,1,seed])  # ROOTS.index('0p') == 1
    g,u = _gas(rng, gas)
    x = _SEEDS[orientation]
    es = np.array([potential(np.vstack([y,g])) for y in _SEEDS])
    v = _temp(x, rng.normal(size=x.shape), .055 + 2*(es.mean()-es[orientation])/(3*CORE-3))
    return np.vstack([x,g]), np.vstack([v,u])


def initial(seed=0, gas=GAS, orientation=0):
    """0p seed crystal, bath index b=seed, orientation j. Same state for both signs."""
    x,v = _initial(seed, gas, orientation)
    return x.copy(), v.copy()


def pair(z):
    """Nearest seed–bath pair at preparation. Preserve these IDs during evolution."""
    x,_ = z
    d = cdist(x[:CORE], x[CORE:])
    i,j = np.unravel_index(d.argmin(), d.shape)
    return int(i), int(j+CORE)


def _integrate(z, dt, stride, blocks=1, warm=0, alpha=0.):
    x,v = (np.ascontiguousarray(q, dtype=np.float64) for q in z)
    if x.ndim != 2 or x.shape != v.shape or x.shape[1] != 3 or len(x) < 2:
        raise ValueError('Expected two arrays shaped (n, 3)')
    if not np.isfinite(x).all() or not np.isfinite(v).all():
        raise ValueError('Nonfinite druse state')
    X = np.empty((2,*x.shape))
    V = np.empty_like(X)
    ledger = np.empty((blocks,7))
    code = _lib().run_lj(len(x),x,v,dt,stride,blocks,blocks,warm,.215,alpha,X,V,ledger)
    if code:
        raise ArithmeticError(f'Druse Verlet failure {code}')
    return (X[1].copy(), V[1].copy()), ledger


def advance(z, s, h=.002, interval=.24):
    """Signed velocity Verlet; free boundaries. No thermostat or atom removal."""
    if s not in (-1,1) or not np.isfinite(h) or h <= 0 or not np.isfinite(interval):
        raise ValueError('Invalid sign or step')
    steps = round(interval/h)
    if steps < 1 or steps > 2**31-1 or abs(steps*h-interval) > 1e-12:
        raise ValueError('Interval must be a positive multiple of h')
    return _integrate(z,s*h,steps)[0]


@lru_cache(maxsize=4)
def _seam(orientation):
    # Seven indexing sites from 0p, j=0. Distances are referred to the chosen j.
    i = look(_SEEDS[0])[5]
    y = _SEEDS[orientation]
    d, j = cKDTree(y).query(y[i], k=13)
    return i[:,None], j[:,1:], d[:,1:]


def observe(z, orientation=0):
    """Read-only measurement after a step. No quantity here drives particle motion."""
    x,v = z
    d = cdist(x[CORE:], x[:CORE])
    coordination = (d <= 1.35).sum(axis=1)
    kind,_,_,_,_,idx,_ = look(x)
    i,j,d0 = _seam(orientation)
    dr = np.linalg.norm(x[i]-x[j],axis=-1)-d0
    k = .5*float((v*v).sum())
    return dict(adsorbed=int((coordination >= 1).sum()),
                anchored=int((coordination >= 3).sum()),
                wet=float((1/(1+(d/1.35)**12)).sum()),
                fcc=int((kind == 1).sum()), hcp=int((kind == 2).sum()),
                twin=int(len(idx)), new_crystal=int((kind[CORE:] != 0).sum()),
                new_twin=int((idx >= CORE).sum()), strain=float(np.sqrt((dr*dr).mean())),
                energy=potential(x)+k, kinetic=k)
