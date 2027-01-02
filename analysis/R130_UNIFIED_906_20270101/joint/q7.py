"""Q7 with 35 spin words, variable FCC geometry and 3+6 bosonic modes.

The 906 hybrid carries complex arrays with shape (..., dim). Evolve each row
linearly. All readouts sum the input rows without dividing by the total mass.
"""
import ctypes as ct
from functools import lru_cache
import math
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import weakref
import numpy as np


@lru_cache(maxsize=1)
def _load():
    source = Path(__file__).with_suffix('.cpp').resolve()
    with TemporaryDirectory(prefix="q7-906-") as work:
        so = Path(work) / 'q7.so'
        subprocess.run([os.environ.get('CXX', 'g++'), '-O3', '-std=c++17',
                        '-ffp-contract=off', '-fPIC', '-shared', str(source),
                        '-o', str(so)], check=True)
        lib = ct.CDLL(str(so))
    p = ct.c_void_p
    for name, result, args in (
        ('q7_error', ct.c_char_p, []),
        ('q7_make', p, [ct.c_int]),
        ('q7_destroy', None, [p]),
        ('q7_dim', ct.c_int, [p]),
        ('q7_batch', ct.c_int, [p, ct.c_size_t, p, ct.c_double, p, ct.c_int, p]),
    ):
        f = getattr(lib, name)
        f.restype, f.argtypes = result, args
    return lib


def _quanta(left, k=9):
    # The iteration order coincides with Engine::Engine in q7_engine.hpp.
    if not k:
        yield ()
        return
    for j in range(left+1):
        for suffix in _quanta(left-j, k-1):
            yield (j,)+suffix


def _mode_energy(radius, dim, omega):
    # The geometry BFS groups configurations by their first shell. Recover
    # their counts from the exact dimensions of each smaller projection.
    counts = []
    for r in range(radius+1):
        blocks = _DIM[r]//35
        counts.append(blocks-sum(c*math.comb(9+r-d, 9) for d,c in enumerate(counts)))
    z = np.vstack([np.tile(np.array(list(_quanta(radius-depth))), (count,1))
                   for depth,count in enumerate(counts)])
    if len(z)*35 != dim or min(counts) < 1:
        raise ArithmeticError("Q7 block layout mismatch")
    return z[:,3:] @ omega


_DIM = (35, 595, 4655, 24675, 102620, 360850, 1120630)
_MASKS = tuple(w for w in range(128) if w.bit_count()==3)
_OCC = np.array([[(w >> i) & 1 for i in range(7)] for w in _MASKS], dtype=np.uint8)


class Q7:
    """Projection by distance of shape plus total number of quanta, R=0..6."""
    words = tuple(''.join(str(i+1) for i in range(7) if w & (1<<i)) for w in _MASKS)

    def __init__(self, radius=1):
        if not isinstance(radius, (int, np.integer)) or not 0 <= radius <= 6:
            raise ValueError('Q7 radius must be an integer in 0..6')
        self.radius = int(radius)
        self._lib = _load()
        self._e = self._lib.q7_make(self.radius)
        if not self._e:
            raise RuntimeError(self._lib.q7_error().decode())
        weakref.finalize(self, self._lib.q7_destroy, self._e)
        self.dim = self._lib.q7_dim(self._e)
        if self.dim != _DIM[self.radius]:
            raise ArithmeticError(('Q7 dimension', self.radius, self.dim))
        self.n = np.tile(_OCC.T, (1, self.dim//35))
        self.omega = 2*np.sin(np.pi*np.repeat([1,2,3],2)/7)
        phi = np.column_stack([f((2*np.pi*k/7)*np.arange(7))*math.sqrt(2/7)
                               for k in (1,2,3) for f in (np.cos,np.sin)])
        self.C = (np.roll(phi,-1,axis=0)-phi)/np.sqrt(2*self.omega)
        self._energies = _mode_energy(self.radius, self.dim, self.omega)
        for a in (self.n, self.C, self.omega, self._energies):
            a.flags.writeable = False

    def initial(self, word='246'):
        x = np.zeros(self.dim, dtype=np.complex128)
        x[self.words.index(str(word))] = 1.
        return x

    def _checked(self, psi):
        x = np.ascontiguousarray(psi, dtype=np.complex128)
        if x.shape[-1] != self.dim:
            raise ValueError(f'expected last axis of size {self.dim}')
        return x

    def evolve(self, psi, dt, load=None):
        """Apply exp(-i dt [H + sum L_mu(b_mu+b_mu^dag)]) at fixed real load."""
        x = self._checked(psi).copy()
        f = np.zeros(6) if load is None else np.ascontiguousarray(load, dtype=float)
        vary = f.shape != (6,)
        if vary:
            f = np.ascontiguousarray(np.broadcast_to(f, x.shape[:-1]+(6,)))
        if not np.isfinite(dt) or not np.isfinite(f).all():
            raise ValueError("nonfinite Q7 input")
        if self._lib.q7_batch(self._e, x.size//self.dim, x.ctypes.data, float(dt),
                             f.ctypes.data, int(vary), None):
            raise ArithmeticError(self._lib.q7_error().decode())
        return x

    def _field_edge(self, psi):
        x = self._checked(psi)
        out = np.empty(7, dtype=float)
        if self._lib.q7_batch(self._e, x.size//self.dim, x.ctypes.data, 0.,
                             None, 0, out.ctypes.data):
            raise ArithmeticError(self._lib.q7_error().decode())
        return out

    def q(self, psi):
        return self._field_edge(psi)[:6]

    def edge(self, psi):
        return float(self._field_edge(psi)[6])

    def marginals(self, psi):
        return np.sum(np.abs(self._checked(psi).reshape(-1,35))**2, axis=0)

    def occupation(self, psi, site=None):
        p = self.marginals(psi) @ _OCC
        return p if site is None else float(p[site])

    def elastic(self, psi):
        z = np.abs(self._checked(psi).reshape(-1,self.dim//35,35))**2
        return float(z.sum(axis=(0,2)) @ self._energies)

    def phase(self, psi, site, angle):
        """Local unitary, 0-based site. Scalar or one angle per row."""
        x = self._checked(psi)
        if not 0 <= site < 7:
            raise ValueError('Q7 site outside 0..6')
        t = np.broadcast_to(np.asarray(angle, dtype=float), x.shape[:-1])
        return x*np.exp(-1j*t[...,None]*self.n[site])

    def observe(self, psi):
        p = self.marginals(psi)
        y = self._field_edge(psi)
        return dict(norm=float(p.sum()), edge=float(y[6]), occupation=p @ _OCC,
                    q=y[:6], probabilities=p, elastic=self.elastic(psi))
