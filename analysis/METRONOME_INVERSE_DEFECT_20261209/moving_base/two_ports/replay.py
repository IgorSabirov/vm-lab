"""Replay the discrete acceleration and velocity matching of the untouched rail.
One particle uses the full.cpp RK4 and right-switch convention."""
import numpy as np
from full import run


def sham_forcing(initial, period, h):
    n = 1000
    count = round(2*period/h)
    history, _ = run(initial, 2*period, h, history=count)
    rows = np.vstack((initial, history))
    shape = np.r_[np.zeros(300), .1*np.ones(700)]
    q = rows[:-1, 1:1+n]
    v = rows[:-1, 1+n:1+2*n]
    signs = rows[:-1, 1+2*n:]
    z = 16*q*q
    force = signs*(1-shape*z/(1+z))-v
    acceleration = (-.38*rows[:-1,0] - .00008*force.sum(axis=1))/.92
    correction = rows[:-1,0] + h*acceleration - rows[1:,0]
    return zip(acceleration.tolist(),correction.tolist())


def free_step(q,v,s,shape,acc,h):
    def slope(q0,v0):
        z = 16*q0*q0
        return s*(1-shape*z/(1+z))-v0-acc
    k1 = slope(q,v)
    v2 = v+.5*h*k1
    k2 = slope(q+.5*h*v,v2)
    v3 = v+.5*h*k2
    k3 = slope(q+.5*h*v2,v3)
    v4 = v+h*k3
    k4 = slope(q+h*v3,v4)
    return q+h*(v+2*v2+2*v3+v4)/6, v+h*(k1+2*k2+2*k3+k4)/6


def first_right(q,v,s,shape,h,forcing):
    for k,(acc,corr) in enumerate(forcing):
        end_q,end_v = free_step(q,v,s,shape,acc,h)
        if s*end_q >= .25:
            lo,hi = 0.,h
            for _ in range(45):
                mid = (lo+hi)/2
                trial,_ = free_step(q,v,s,shape,acc,mid)
                if s*trial >= .25:
                    hi = mid
                else:
                    lo = mid
            dt = (hi+lo)/2
            if s>0:
                return k*h+dt
            q,v = free_step(q,v,s,shape,acc,dt)
            s = -s
            end_q,end_v = free_step(q,v,s,shape,acc,h-dt)
        q,v = end_q,end_v+corr
    raise ValueError("right switch outside replay")


def replay_forks(initial,period,h,forks,tags,delta):
    forcing = list(sham_forcing(initial,period,h))
    ans = {}
    for writes in forks:
        row = []
        for index,write in zip(tags,writes):
            q,v,s = initial[1+index],initial[1001+index],initial[2001+index]
            row.append(first_right(q,v-delta*write,s,.1*(index>=300),h,forcing)/period)
        ans[writes]=np.array(row)
    return ans
