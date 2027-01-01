"""Reproduce the deterministic preparation tests with the original field solver."""
import csv
from pathlib import Path
from unittest.mock import patch

import numpy as np

import fields

HERE = Path(__file__).resolve().parent
BASE = fields.initial
MU = 0.4


def prepare(x, kind, value):
    y, p = BASE(x, 'full')
    if kind == 'shift':
        y[1, 1:-1] += value
    elif kind == 'background':
        # No kink in b. Pi at both ends is also an exact stationary b background.
        y[1] = value
        p[1] = 0
    elif kind == 'anti':
        y[1] = 2*np.pi-y[1]
        p[1] *= -1
    elif kind in ('packet', 'balanced'):
        # Opposite initial velocities of a localized deformation in the second row.
        # An optional distant companion compensates the total initial field current.
        centers = (2., 90.) if kind == 'balanced' else (2.,)
        slopes = []
        for center in centers:
            z = (x-center)/3.
            shape = np.maximum(0., 1.-z*z)
            y[1] += 3.*shape**3
            taper = np.clip(np.abs(x-center)-3., 0., 1.)
            p[1] *= taper*taper*(3.-2.*taper)
            slopes.append((-6.*z)*shape**2)
        direction = slopes[0].copy()
        if len(slopes)==2:
            grad = np.gradient(y[1],x)
            scale = np.dot(grad,slopes[0])/np.dot(grad,slopes[1])
            direction -= scale*slopes[1]
        p[1] += value*direction
    else:
        raise ValueError(kind)
    return y, p


def run(dx, length, g, kind, value, end, fork_end=None):
    def make(x, mode):
        return prepare(x, kind, value)
    with patch.object(fields, 'initial', make):
        result = fields.evolve(dx, length, g, MU, 'full', end)
    rows = result['rows']
    start, last = rows[0], rows[-1]
    first = next((r for r in rows if r['walls'] >= 2), None)
    near_eight = next((r for r in rows if r['t']==8), None)
    record = dict(dx=dx, half_length=length, g=g, kind=kind, value=value,
                  E0=start['E'], O0=start['O_integral'], Opeak=max(r['O_integral'] for r in rows),
                  first_two_t=first['t'] if first else None, E8=near_eight['EB'] if near_eight else None,
                  walls8=near_eight['walls'] if near_eight else None, end=end,
                  walls_end=last['walls'], EB_end=last['EB'], c_center_end=last['center_turns']*fields.TAU)
    if fork_end:
        fork = fields.evolve(dx, length, g, MU, 'fork', fork_end, checkpoint=result['checkpoint'])
        final = fork['rows'][-1]
        record.update(fork_end=fork_end, fork_walls=final['walls'], fork_EB=final['EB'],
                      fork_wall=final['wall'], fork_center=final['center_turns']*fields.TAU)
    return record


def write_csv(name, rows):
    with (HERE/name).open('w', newline='') as stream:
        writer=csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    phase = [run(.4, 66.4, g, 'shift', v, 40) for g in (15, 18, 20)
             for v in np.arange(9)*np.pi/4]
    phase.extend(run(.4,66.4,15,'background',v,40) for v in (0,np.pi))
    write_csv('phase.csv',phase)
    matched = [run(dx,128.,15.,kind,sign,40,120) for kind in ('packet','balanced')
               for dx in (.4,.2,.1) for sign in (-1,1)]
    write_csv('matched.csv', matched)
    initial_checks = []
    for kind in ('packet','balanced'):
        for dx in (.4,.2,.1):
            x=np.linspace(-128.,128.,round(256./dx)+1)
            y1,p1=prepare(x,kind,-1)
            y2,p2=prepare(x,kind,1)
            np.testing.assert_array_equal(y1,y2)
            np.testing.assert_array_equal(p1*p1,p2*p2)
            overlap=np.sin(y1[0]/2)**2*np.sin(y1[1]/2)**2
            flux1=-24*p1[1]*np.gradient(y1[1],x)
            flux2=-24*p2[1]*np.gradient(y2[1],x)
            if kind=='balanced':
                np.testing.assert_allclose(dx*np.sum(flux1),dx*np.sum(flux2),atol=1.e-10,rtol=0.)
            initial_checks.append(dict(kind=kind,dx=dx,initial_kink_b_crossings=len(fields.roots(x,y1[1],np.pi)),
                                       max_field_delta=np.max(abs(y1-y2)),max_p2_delta=np.max(abs(p1*p1-p2*p2)),
                                       O0=dx*np.sum(overlap), flux1=dx*np.sum(flux1),flux2=dx*np.sum(flux2)))
    write_csv('matched_initial.csv', initial_checks)
