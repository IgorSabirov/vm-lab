"""Fixed preparation at the end of the warm phase, prior to the original quench."""
from functools import lru_cache
import numpy as np
from . import druse


def rebuild():
    """Use only for preparing the released state. Time evolution uses advance()."""
    z = druse.initial(seed=0, gas=1450, orientation=0)
    return druse._integrate(z, dt=.004, stride=60, blocks=225, warm=225, alpha=.62)[0]


@lru_cache(maxsize=1)
def _load():
    a = np.loadtxt(druse.HERE / 'grown.csv', delimiter=',')
    if a.shape != (1529, 6) or not np.isfinite(a).all():
        raise ValueError('Unexpected warm-growth state')
    return a


def grown():
    """An identical initial snapshot for both signs. The thermostat is now off."""
    a = _load()
    return a[:,:3].copy(), a[:,3:].copy()
