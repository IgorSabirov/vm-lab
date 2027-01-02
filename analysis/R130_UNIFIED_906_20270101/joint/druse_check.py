"""Druse validation without couplings. Run as a module to emit a JSON record."""
import argparse
import hashlib
import json
import numpy as np
from scipy.spatial.distance import cdist

from . import druse
from .grown import grown, rebuild

EXPECTED = "db592624ac5885dea477c53bd220a1b7f3a6597a07aa20cb964932086c33d5cd"


def _members(z):
    x = z[0]
    kind,_,_,_,_,idx,_ = druse.look(x)
    contacts = (cdist(x[druse.CORE:],x[:druse.CORE]) <= 1.35).sum(axis=1)
    def ids(q):
        return set(np.flatnonzero(q).tolist())
    return dict(adsorbed=ids(contacts >= 1), anchored=ids(contacts >= 3),
                new_crystal=ids(kind[druse.CORE:] != 0),
                new_twin=set((idx[idx>=druse.CORE]-druse.CORE).tolist()))


def _momenta(z):
    x,v = z
    return np.r_[v.sum(axis=0), np.cross(x,v).sum(axis=0)]


def trial(z0, sign, h):
    z = z0
    e0 = druse.energy(z0)
    p0 = _momenta(z0)
    rows = [_members(z0)]
    drift = momentum = 0.
    for _ in range(9):
        z = druse.advance(z,sign,h)
        rows.append(_members(z))
        drift = max(drift, abs(druse.energy(z)-e0)/len(z[0]))
        momentum = max(momentum, float(abs(_momenta(z)-p0).max()))
    final = druse.observe(z)
    changes = {}
    for key in rows[0]:
        before, after = rows[0][key], rows[-1][key]
        counts = [len(q[key]) for q in rows]
        gained, lost = after-before, before-after
        if final[key] != counts[-1] or len(gained)-len(lost) != counts[-1]-counts[0]:
            raise ArithmeticError('Inconsistent population count')
        changes[key] = dict(counts=counts, gained=len(gained), lost=len(lost),
                            gained_at_last_three=len(gained & rows[-2][key] & rows[-3][key]))
    for _ in range(9):
        z = druse.advance(z,-sign,h)
    echo = max(float(abs(a-b).max()) for a,b in zip(z,z0))
    if echo > 1e-8 or momentum > 1e-8 or drift > 1e-4:
        raise ArithmeticError((echo, momentum, drift))
    return dict(sign=sign,h=h,end=final,changes=changes,echo_max=echo,
                angular_or_linear_momentum_max=momentum,max_abs_energy_per_atom=drift)


def check(original=False):
    base = druse.initial(gas=1450)
    if abs(druse.energy(base)+568.4206864085538) > 1.e-9:
        raise ArithmeticError('Source energy')
    if [druse.observe(druse.initial(orientation=j), j)['twin'] for j in range(4)] != [7,0,0,7]:
        raise ArithmeticError('Source orientations')
    ans = {}
    for name, z in [('cold64',druse.initial()),('cold1450',base),('grown',grown())]:
        levels = [.002,.001] + ([.0005] if name=='grown' else [])
        ans[name] = dict(pair=druse.pair(z), initial=druse.observe(z),
                         runs=[trial(z,s,h) for s in (1,-1) for h in levels])
    if original:
        # Only the historical check uses the open preparation with cooling.
        warm = rebuild()
        s60, history = druse._integrate(base,.004,60,250,225,.62)
        sha = hashlib.sha256(s60[0].tobytes()).hexdigest()
        ans['original'] = dict(E0=float(history[0,4]), Kseed=.5*float((base[1][:druse.CORE]**2).sum()),
            warm_equal=all(np.array_equal(a,b) for a,b in zip(warm,grown())),
            original_sha256=EXPECTED, replay_sha256=sha, original_equal=(sha==EXPECTED))
    return ans


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--original', action='store_true', help='also replay the original warm and cooled preparations')
    print(json.dumps(check(parser.parse_args().original), indent=2, allow_nan=False))
