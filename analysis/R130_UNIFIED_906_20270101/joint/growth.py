"""One packet of the seven-seed FCC growth model of Druse_Q7_906."""
import ctypes as ct
from functools import lru_cache
import hashlib
from operator import index
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import weakref

import numpy as np


WORDS = tuple("".join(str(i+1) for i in range(7) if m >> i & 1)
              for m in range(128) if m.bit_count() == 3)
INDEX = {word: i for i, word in enumerate(WORDS)}


def _basis():
    c = np.empty((7, 6))
    for m in range(6):
        phase = 2*np.pi*(1+m//2)/7
        freq = 2*np.sin(phase/2)
        fn = np.sin if m%2 else np.cos
        u = np.sqrt(2./7)*fn(np.arange(8)*phase)
        c[:, m] = np.diff(u)/np.sqrt(2*freq)
    c.flags.writeable = False
    return c


C = _basis()
_PTR, _INT, _REAL = ct.c_void_p, ct.c_int, ct.c_double
_REAL6 = np.ctypeslib.ndpointer(np.float64, ndim=1, shape=(6,), flags="C_CONTIGUOUS")
_OBS = np.ctypeslib.ndpointer(np.int32, ndim=1, shape=(31,), flags="C_CONTIGUOUS")
_XYZ = np.ctypeslib.ndpointer(np.int32, ndim=2, flags="C_CONTIGUOUS")


@lru_cache(maxsize=2)
def _load(spacing):
    if spacing not in (1, 3):
        raise ValueError("spacing must be 1 (close) or 3 (wide)")
    with TemporaryDirectory(prefix="fcc-906-") as root:
        target = Path(root) / "growth.so"
        source = Path(__file__).with_name("growth.cpp")
        subprocess.run([os.environ.get("CXX", "g++"), "-std=c++17", "-O2",
                        "-ffp-contract=off", "-fPIC", "-shared", f"-DSPACING={spacing}",
                        str(source), "-o", str(target)], check=True)
        lib = ct.CDLL(str(target))
    lib.growth_create.argtypes = [_INT, _INT, _REAL, _REAL]
    lib.growth_create.restype = _PTR
    lib.growth_free.argtypes = [_PTR]
    lib.growth_free.restype = None
    lib.growth_packet.argtypes = [_PTR, _REAL6, _INT, _INT, _REAL6, _OBS]
    lib.growth_packet.restype = _INT
    lib.growth_geometry.argtypes = [_PTR, _XYZ, _INT]
    lib.growth_geometry.restype = _INT
    return lib


class Growth:
    """Open deposition. idx is the input stream index, independent of the Q7 state."""

    def __init__(self, idx=14, repeat=0, spacing=3, scale=1., speed=1.):
        if isinstance(idx, str):
            idx = INDEX[idx]
        idx, repeat, spacing = index(idx), index(repeat), index(spacing)
        if not (0 <= idx < 35 and 0 <= repeat < 2**31):
            raise ValueError("invalid feed index or repeat")
        if not (np.isfinite(scale) and np.isfinite(speed) and speed > 0):
            raise ValueError("invalid growth parameters")
        self.lib = _load(spacing)
        self._handle = self.lib.growth_create(idx, repeat, scale, speed)
        if not self._handle:
            raise RuntimeError("growth allocation failed")
        self._release = weakref.finalize(self, self.lib.growth_free, self._handle)
        self.mass = 63

    def close(self):
        self._release()
        self._handle = None

    def step(self, q, mask=7, back=True):
        """Apply one 224-particle packet. Return six real loads and observables."""
        if not self._handle:
            raise RuntimeError("growth state closed")
        mask = index(mask)
        if np.iscomplexobj(q):
            raise TypeError("expected six real quadrature means")
        q = np.ascontiguousarray(q, dtype=np.float64)
        if q.shape != (6,) or not np.isfinite(q).all() or not 0 <= mask <= 7:
            raise ValueError("expected q of shape (6,) and mask 0..7")
        load, obs = np.empty(6, np.float64), np.empty(31, np.int32)
        if self.lib.growth_packet(self._handle, q, mask, int(bool(back)), load, obs):
            self.close()
            raise RuntimeError("invalid growth transition")
        self.mass = int(obs[1])
        fields = ("step mass max_height reflected contacts first first_mass "
                  "accepted dissolved detached").split()
        values = dict(zip(fields, map(int, obs[:10])))
        for i, name in enumerate(("mass7", "height7", "reflected7")):
            values[name] = tuple(map(int, obs[10+7*i:17+7*i]))
        return load, values

    def geometry(self):
        """Snapshot in (grain, x, y, z) lexicographic order, grain numbered 0..6."""
        if not self._handle:
            raise RuntimeError("growth state closed")
        a = np.empty((self.mass, 4), np.int32)
        if self.lib.growth_geometry(self._handle, a, self.mass):
            raise RuntimeError("invalid mass counter")
        return a[np.lexsort(a.T[::-1])]

    def digest(self):
        """SHA-256 of geometry only. Excludes ordering of surface bonds and RNG state."""
        return hashlib.sha256(self.geometry().astype("<i4", copy=False).tobytes()).hexdigest()
