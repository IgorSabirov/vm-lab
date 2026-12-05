"""Spatial winding, material displacement and independent frequency readouts."""
import argparse
import csv
from fractions import Fraction
import json
from math import cosh, log, pi, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp

import r130_reference as r

ELL = 2 * log((1 + sqrt(5)) / 2)
PHASE = (0, 2, 10, 8)  # b1,b2 in Gray order. This is an internal clock face.
EPS = (1, -1)


def degree(values, period):
    values = np.asarray(values, dtype=float)
    raw = np.roll(values, -1) - values
    lifted = (raw + period/2) % period - period/2
    if np.any(np.isclose(abs(lifted), period/2)):
        raise ValueError("The snapshot contains an ambiguous half-period edge.")
    total = sum(lifted) / period
    assert abs(total-round(total)) < 1e-10
    return round(total), lifted


def crossing_times(signal, dt):
    """Angular frequency from successive ascending zero crossings; no input frequency."""
    samples = np.asarray(signal)
    crosses = np.flatnonzero((samples[:-1] < 0) & (samples[1:] >= 0))
    assert len(crosses) >= 3
    times = dt*(crosses - samples[crosses]/(samples[crosses+1] - samples[crosses]))
    return times


def frequency(signal, dt):
    times = crossing_times(signal,dt)
    return 2*pi*(len(times)-1)/(times[-1]-times[0])


def r130_trial(winding, block, two_kicks=False):
    base_size = 4*block
    count = abs(winding)*base_size
    signs = 1 if winding > 0 else -1
    labels = [PHASE[signs*(j//block) % 4] for j in range(count)]
    start = [x | (5 if j==0 or (two_kicks and j==base_size) else 0)
             for j,x in enumerate(labels)]
    graph, quiet = r.named(start), r.named(labels)
    values, zero, reported, returns = [], [], set(), []
    phases = np.exp(-2j*pi*np.arange(count)/count)
    atom_order = [u for u,_ in graph]
    for tick in range(4*count+1):
        lookup = dict(graph)
        words = [lookup[u] for u in atom_order]
        texture = [PHASE.index(v & 10) for v in words]
        reported.add(degree(texture,4)[0])
        packet = np.array([float(bool(v & 1)) for v in words])
        assert all(bool(v & 1)==bool(v & 4) for v in words)
        values.append(float(np.dot(packet,phases).real))
        zero.append(sum(packet))
        if packet[0]:
            returns.append(tick)
        if tick==4*count:
            break
        for _ in range(2):
            graph = r.forward(graph,EPS)
            quiet = r.forward(quiet,EPS)
            names = lambda state: r.canonical(tuple((u,0) for u,_ in state))
            assert names(graph)==names(quiet) and len(graph)==count
    assert reported=={winding} and max(zero)==min(zero)
    if two_kicks:
        assert max(abs(x) for x in values)<1e-12
        return dict(odd_mode_abs_below=1e-12)
    omega = frequency(values,1)
    assert abs(omega-2*pi/count)<1e-11 and returns==list(range(0,4*count+1,count))
    return dict(w=winding,vertices=count,omega0=0,omega1=round(omega,12),
                shape_contrast=0,period_in_double_steps=round(2*pi/omega),local_returns=returns)


def active_ports():
    """Release just one a port; track the degree and the full changing ring for 64 F."""
    logbook = []
    for w in (1,2):
        for kick in (1,4):
            for address in (0,4,8,12):
                labels = [PHASE[(j//4)%4] for j in range(16*w)]
                labels[address] |= kick
                g = r.named(labels)
                lengths = []
                for t in range(65):
                    assert degree([PHASE.index(word & 10) for _,word in g],4)[0]==w
                    assert sum(bool(word & kick) for _,word in g)==1
                    lengths.append(len(g))
                    if t<64:
                        nxt = r.forward(g,EPS)
                        assert r.equal(r.backward(nxt,EPS),g)
                        g = nxt
                assert len(set(lengths))>1
                logbook.append(dict(w=w,bit=kick,address=address,vertices_0_to_64=lengths))
    return logbook


def geometry_trial(winding, cells, b, polarisation, amplitude, store_traces):
    """One transverse polarisation of a test Nambu-Goto string, in static gauge."""
    count = abs(winding)*cells
    heights = (np.sign(winding)*np.arange(count) % cells)*(ELL/cells)
    measured, steps = degree(heights, ELL)
    assert measured==winding
    dz = float(np.mean(steps))
    assert np.max(abs(steps-dz))<1e-12
    h = sqrt(b)*abs(dz)
    # Mid-edge metric times coordinate difference in the lifted Sol frame.
    # x=e^z u, y=e^-z u. The material normal u is periodic on the cover.
    plus = np.exp(polarisation*dz/2)
    minus = 1/plus
    def rhs(u,p):
        grad = (plus*np.roll(u,-1)-minus*u)/h
        speed = np.sqrt((1+grad**2)/(1+p**2))
        stress = grad/speed
        return p*speed, (minus*stress-plus*np.roll(stress,1))/h
    def energy(u,p):
        grad = (plus*np.roll(u,-1)-minus*u)/h
        excess = p*p+grad*grad+p*p*grad*grad
        return float(h*np.sum(excess/(1+np.sqrt(1+excess))))
    u,p = np.zeros(count),np.zeros(count)
    u[0] = amplitude
    initial_energy = energy(u,p)
    probe = np.cos(2*pi*np.arange(count)/count)
    # Set dt from the one-wrap cell spacing; the two preparations share this clock.
    dt = h/4
    times = dt*np.arange(int(np.ceil(26*sqrt(b)/dt))+1)
    def derivative(time,state):
        du,dp = rhs(state[:count],state[count:])
        return np.concatenate((du,dp))
    evolution = solve_ivp(derivative,(0,times[-1]),np.concatenate((u,p)),
                          method="DOP853",t_eval=times,rtol=1e-10,atol=amplitude*1e-11)
    assert evolution.success
    displacements = evolution.y[:count]
    z0 = displacements.sum(axis=0)/amplitude
    z1 = probe@displacements/amplitude
    relative_energy_error = max(abs(energy(state[:count],state[count:])/initial_energy-1)
                                for state in evolution.y.T[::max(1,len(times)//64)])
    assert relative_energy_error<1e-6
    omega0,omega1 = frequency(z0,dt),frequency(z1,dt)
    analytic0 = 2*(cosh(dz)-1)/h**2
    analytic1 = analytic0 + 4*np.sin(pi/count)**2/h**2
    assert abs(omega0/sqrt(analytic0)-1)<2e-5
    assert abs(omega1/sqrt(analytic1)-1)<2e-5
    if store_traces is not None:
        store_traces.extend((winding,cells,b,polarisation,amplitude,i*dt,a,c)
                            for i,(a,c) in enumerate(zip(z0,z1)))
    crossings = []
    for signal in (z0,z1):
        times = crossing_times(signal,dt)
        crossings.append(dict(count=len(times), first=round(float(times[0]),7),
                              last=round(float(times[-1]),7)))
    return dict(w_snapshot=measured,cells_per_wrap=cells,b=b,normal=polarisation,
                ascending_crossings=crossings,
                displacement=amplitude,omega0=round(omega0,8),omega1=round(omega1,8),
                squared_gap=round(omega1**2-omega0**2,8),energy_error_below_1e_6=bool(relative_energy_error<1e-6))


def q09_trial(donor=None):
    grid = [(x,y) for x in range(3) for y in range(3)]
    row = [(0,0),(1,0),(2,0)]
    double = row + [(0,0),(0,1),(1,1),(2,1),(0,1)]
    contours = [row,row*2,double]
    def winding(coords,path):
        return [degree([coords[v][j] for v in path],3)[0] for j in (0,1)]
    equilibrium = {k:tuple(map(Fraction,k)) for k in grid}
    eps, load = Fraction(1,64),Fraction(1,4)
    zero = {k:(0,0) for k in grid}
    start = equilibrium.copy()
    start[1,0] = (1,eps)
    initial_p = dict(zero)
    initial_p[1,0] = (0,eps)
    def impulse(positions,momenta,cells):
        p = {k:list(v) for k,v in momenta.items()}
        for x,y in cells:
            corners = [(x,y),(x+1,y),(x+1,y+1),(x,y+1)]
            for i,k in enumerate(corners):
                a,b = (positions[corners[n%4]] for n in (i-1,i+1))
                p[k][0] += load*(b[1]-a[1])/2
                p[k][1] += load*(a[0]-b[0])/2
        p = {k:tuple(v) for k,v in p.items()}
        return {k:tuple(a+b for a,b in zip(positions[k],p[k])) for k in grid},p
    def odd_displacement(path):
        displacements = [float(start[q][1] - equilibrium[q][1]) for q in path]
        return abs(np.exp(-2j*pi*np.arange(len(path))/len(path))@displacements)/len(path)
    weight = [odd_displacement(c) for c in contours]
    assert weight[1]<1e-12 and abs(weight[2]-float(eps)/8)<1e-12
    histories = []
    for shape,momentum in ((start,zero),(equilibrium,initial_p)):
        retained,p = shape,momentum
        for t in range(9):
            assert [winding(retained,c) for c in contours]==[[1,0],[2,0],[2,0]]
            assert retained[1,0][1] == (eps if shape is start else t*eps)
            assert all(retained[v]==equilibrium[v] for v in grid if v!=(1,0))
            q,p_new = impulse(retained,p,[])
            if donor:
                positions, next_p = donor[0].virtual_kick(retained,p,donor[1],load)
                assert (positions,next_p)==(q,p_new)
                assert donor[2].drift(retained,p,Fraction(1))==q
            retained,p = q,p_new
        histories.append("static" if shape is start else "linear")
    shifted, original = [impulse(q,zero,[(0,0)]) for q in (start,equilibrium)]
    delta = {k:tuple(a-b for a,b in zip(shifted[1][k],original[1][k])) for k in grid}
    nonzero = {k:v for k,v in delta.items() if any(v)}
    assert nonzero=={(0,0):(load*eps/2,0),(1,1):(-load*eps/2,0)}
    if donor:
        for q,out in ((start,shifted),(equilibrium,original)):
            assert donor[0].virtual_kick(q,zero,donor[3],load)==out
    # A second registered type of kick, conditional on the same occupied cell.
    q2,p2 = impulse(*shifted,[(0,0)])
    q2_control,p2_control = impulse(*original,[(0,0)])
    dy = {k:v[1]-p2_control[k][1] for k,v in p2.items() if v[1]!=p2_control[k][1]}
    assert dy=={(1,0):Fraction(1,2048),(0,1):Fraction(-1,2048)}
    assert q2[1,0][1]-q2_control[1,0][1]==eps+Fraction(1,2048)
    if donor:
        for prior,post in ((shifted,(q2,p2)),(original,(q2_control,p2_control))):
            assert donor[0].virtual_kick(*prior,donor[3],load)==post
            assert min(donor[2].minimum(poly,Fraction(1)) for _,_,poly in
                       donor[2].area_polynomials(prior[0],post[1]))>0
    return dict(geometry="3x3 flat periodic mesh",spatial_degrees=[winding(start,c) for c in contours],
                edge_counts=list(map(len,contours)),distinct_vertices=[len(set(c)) for c in contours],
                first_harmonic_initial_amplitudes=[round(x,12) for x in weight],
                force_free_displacement=histories[0],force_free_velocity_kick=histories[1],
                same_vertex_twice_alias=True, distinct_second_row_displacement=0,
                loaded_difference_in_px={str(k):str(v[0]) for k,v in nonzero.items()},
                loaded_difference_in_py=0, second_loaded_difference_in_py={str(k):str(v) for k,v in dy.items()},
                second_loaded_local_displacement=str(q2[1,0][1]-q2_control[1,0][1]))


def run(donor,traces):
    r130 = [r130_trial(w,4) for w in (1,2,-1,-2)]
    ratio = (r130[1]["omega1"]/r130[0]["omega1"])**2
    assert abs(ratio-.25)<1e-10
    models, forecasts = [], []
    for n in (16,32,64):
        first,second = [geometry_trial(w,n,1,1,1e-6,traces) for w in (1,2)]
        models.extend((first,second))
        ratio = second['squared_gap']/first['squared_gap']
        prediction = sqrt(first['omega0']**2+first['squared_gap']/4)
        corrected = sqrt(first['omega0']**2+first['squared_gap']/(4*np.cos(pi/(2*n))**2))
        assert abs(second['omega1']-corrected)<1e-5
        forecasts.append(dict(cells=n,gap_ratio=round(ratio,8),
                              doubled_continuum_prediction=round(prediction,8),
                              doubled_grid_prediction=round(corrected,8)))
    assert abs(forecasts[-1]['gap_ratio']-.25)<2e-4
    assert all(a['gap_ratio']>b['gap_ratio'] for a,b in zip(forecasts,forecasts[1:]))
    tests = [geometry_trial(w,32,b,pol,amp,traces) for w,b,pol,amp in
             ((-2,1,1,1e-6),(2,1,-1,1e-6),(2,4,1,1e-6),(2,1,1,1e-5))]
    for test in tests:
        assert abs(test['omega1']*sqrt(test['b'])-models[3]['omega1'])<1e-5
    return dict(units="R130 clock F^2; Sol target time; Q09 unit drift interval",
                native_port=r130,port_gap_ratio=.25, identical_laps=r130_trial(2,4,True),
                active_port=active_ports(),
                mechanical_mesh=q09_trial(donor), test_string=models, controls=tests,
                gap_ratios=forecasts)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--q09-root",type=Path)
    parser.add_argument("--signals",type=Path)
    args=parser.parse_args()
    donor=None
    if args.q09_root:
        root=args.q09_root.resolve()/"experiments"
        for sub in ("second-free-link","sheet-feedback","sheet-area","gauge-controls"):
            sys.path.insert(0,str(root/("EXP-q09-"+sub)))
        import dynamics, geometry, mesh
        vacant=tuple(np.zeros((1,3,3),dtype=int) for _ in range(2))
        donor=(dynamics,vacant,geometry,mesh.neutral_links((0,0),(2,2)))
    traces=[] if args.signals else None
    results=run(donor,traces)
    if args.signals:
        with args.signals.open("w",newline="") as stream:
            writer=csv.writer(stream)
            writer.writerow(("w","cells_per_wrap","b","normal","amplitude","target_time","mode0","mode1"))
            writer.writerows(traces)
    print(json.dumps(results,indent=2))
