"""Audit the momentum-noise example, preserving its random draws when pinning ends."""
import math
import numpy as np
from audit import fields, prepare, write_csv


def run(phi, seed, pin):
    dx, half_length, end = .4, 66.4, 40.
    x = np.linspace(-half_length, half_length, 333)
    y,p = prepare(x, 'shift', phi)
    y0 = y[:, [0,-1]].copy()
    dt = .25/math.ceil(.25/(.24*dx))
    rng = np.random.default_rng(seed)
    accel = fields.accelerations(y,dx,15.,.4,True)
    for _ in range(round(end/dt)):
        p += .5*dt*accel
        kick = .05*np.sqrt(dt)*rng.standard_normal(p.shape)
        if pin:
            kick[:, [0,-1]] = 0
        p += kick
        y += dt*p
        accel = fields.accelerations(y,dx,15.,.4,True)
        p += .5*dt*accel
    final = fields.observables(x,y,p,15.,.4)
    if pin:
        np.testing.assert_array_equal(y[:,[0,-1]],y0)
    return dict(phi=phi,seed=seed,pin=pin,c_left=y[2,0],c_right=y[2,-1],
                walls=final['walls'],EB=final['EB'])


if __name__ == '__main__':
    rows=[run(phi,seed,pin) for seed in [123,*range(16)] for phi in (0,np.pi) for pin in (False,True)]
    write_csv('noise.csv', rows)
    for r in rows[:4]: print(r)
