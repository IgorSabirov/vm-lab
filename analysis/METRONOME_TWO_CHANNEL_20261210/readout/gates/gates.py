"""Run with Python 3, SciPy, NumPy and GNU C++ with libquadmath."""
import csv
import ctypes as ct
import json
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.constants import hbar
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq, minimize_scalar
from scipy.stats import skew, kurtosis, kstest, normaltest, norm

ROOT = Path(__file__).resolve().parent
ORBIT = json.loads((ROOT / 'orbit.json').read_text())
PERIOD, RADIUS = ORBIT['period_s'], ORBIT['radius_m']
LENGTH = .025
EPS = np.array([25, 50, 100, 200])*1e-6
TOLERANCES = (.0001, .001, .01, .05)
PTR = ct.POINTER(ct.c_double)
SEED = 20261211
PAIRS = 32768


def ptr(x):
    return x.ctypes.data_as(PTR)


def write_csv(filename, rows):
    with (ROOT / filename).open('w', newline='') as f:
        writer = csv.DictWriter(f, rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def build(tmp):
    source = (ROOT / 'dynamics.cpp').read_text()
    core = source[source.index('using State'):source.index('extern "C" void advance')]
    core = core.replace('double', '__float128')
    for fn, quad_name in [('sin','sinq'), ('cos','cosq'), ('tanh','tanhq')]:
        core = core.replace('std::'+fn+'(', quad_name+'(')
    (tmp/'quad.inc').write_text(core)
    libs = []
    for stem in ['dynamics', 'impulse']:
        binary = tmp/(stem+'.so')
        subprocess.run(['g++','-std=gnu++17','-O2','-shared','-fPIC','-I'+str(tmp),
                        str(ROOT/(stem+'.cpp')),'-lquadmath','-o',str(binary)],check=True)
        libs.append(ct.CDLL(str(binary)))
    lib, quad = libs
    lib.advance.argtypes=[PTR,ct.c_double,ct.c_int,ct.c_double,ct.c_int,ct.c_int,PTR]
    lib.matrices.argtypes=[PTR,ct.c_double,PTR,PTR]
    quad.direct.argtypes=[PTR,ct.c_double,ct.c_double,ct.c_double,ct.c_int,PTR]
    return lib, quad


class Run:
    def __init__(self, lib):
        self.lib = lib
        start = np.array(ORBIT['state_at_A_turn'])
        self.crossing = brentq(lambda t:self.advance(start,t)[3],.1*PERIOD,.4*PERIOD,xtol=1e-15)
        self.q = self.advance(start,self.crossing)
        self.omega = abs(self.q[9])
        self.v = LENGTH*self.omega
        self.invmass = self.impulse_column(self.q)[3]*LENGTH**2

    def advance(self, q, t, step=1e-5):
        a = q.copy()
        n = max(1,int(np.ceil(abs(t)/step)))
        self.lib.advance(ptr(a),RADIUS,0,t/n,n,n,None)
        return a

    def impulse_column(self,q):
        matrix, f = np.empty((6,6)), np.empty(6)
        self.lib.matrices(ptr(q),RADIUS,ptr(matrix),ptr(f))
        return np.linalg.solve(matrix,np.eye(6)[3])

    def gains(self,q,dt,n,jump=1e-9):
        traces=[]
        dv=self.impulse_column(q)
        for sign in (-1,1):
            a=q.copy()
            a[6:]+=sign*dv*jump
            history=np.empty((n,12))
            self.lib.advance(ptr(a),RADIUS,0,dt,n,1,ptr(history))
            traces.append(history[:,3].copy())
        return (traces[1]-traces[0])/(2*jump)

    def timestamp_response(self):
        # Measure the slope of F(t), with the phase shift as a time interval.
        d=1e-6
        return -(np.sin(self.advance(self.q,d)[3])-np.sin(self.advance(self.q,-d)[3]))/(2*d)


def g1_g2(run, quad):
    data=[]
    mass=1/run.invmass
    slope=run.timestamp_response()
    for k in range(7):
        for eps in EPS:
            he=hbar*10**k
            sigma=eps*slope
            kick=he/(2*sigma)
            rows=[]
            for n in [16,32]:
                a=np.empty(2)
                quad.direct(ptr(run.q),RADIUS,kick,.001,n,ptr(a))
                rows.append(LENGTH*a)
            sv,sx=rows[-1]
            data.append(dict(k=k,epsilon_us=round(eps*1e6),hbar_eff=he,sv_m_s=sv,sx_1ms_m=sx,
                             invariant=2*mass*run.v*eps*sv/he,
                             refinement_relative_sx=rows[0][1]/sx-1))
    write_csv('g1_grid.csv',data)
    assert max(abs(r['invariant']-1) for r in data)<1e-4
    assert max(abs(r['refinement_relative_sx']) for r in data)<1e-4
    fits=[]
    for k in range(7):
        group=[r for r in data if r['k']==k]
        fits.append(dict(k=k,sv_log_slope=np.polyfit(np.log(EPS),np.log([r['sv_m_s'] for r in group]),1)[0],
                         sx_1ms_log_slope=np.polyfit(np.log(EPS),np.log([r['sx_1ms_m'] for r in group]),1)[0]))
    write_csv('g2_slopes.csv',fits)
    edges=[]
    for step,jump in [(2e-5,2e-9),(1e-5,1e-9)]:
        t=np.arange(1,round(.07/step)+1)*step
        gain=run.gains(run.q,step,len(t),jump)
        ratio=gain/(t*run.impulse_column(run.q)[3])
        crossing=[]
        for tol in TOLERANCES:
            err=np.abs(ratio-1)-tol
            idx=np.flatnonzero(err>=0)[0]
            assert idx>0
            root=t[idx-1]-err[idx-1]*(t[idx]-t[idx-1])/(err[idx]-err[idx-1])
            crossing.append(root)
        edges.append(crossing)
    curves=[dict(tau_s=x,relative_to_ballistic=y) for x,y in zip(t,ratio)]
    write_csv('g2_ballistic.csv',curves)
    assert np.max(np.abs(np.diff(edges,axis=0)))<2e-7
    ii=np.where(np.isclose(t,.001,atol=1e-14))[0][0]
    # Broaden only the meter momentum at fixed readout noise (mixed Gaussian probe).
    eps=1e-4
    control=np.empty(2)
    quad.direct(ptr(run.q),RADIUS,2*hbar*1e6/(2*eps*slope),.001,32,ptr(control))
    broadened=2*mass*run.v*eps*LENGTH*control[0]/(hbar*1e6)
    assert abs(broadened-2)<1e-8
    def sensitivity(dt):
        state=run.advance(run.q,dt)
        return abs(np.cos(state[3])*state[9])
    best=minimize_scalar(lambda dt:-sensitivity(dt),bounds=(-.01,.01),method='bounded',options={'xatol':1e-11})
    return dict(broadened_invariant=broadened,local_best_time_after_crossing_s=best.x,
                local_best_slope_over_crossing=-best.fun/run.omega,
                max_invariant_relative_error=max(abs(r['invariant']-1) for r in data),
                max_relative_fine_coarse_sx=max(abs(r['refinement_relative_sx']) for r in data),
                epsilon_slopes=fits, hbar_slopes={key:[float(np.polyfit(np.arange(7),np.log10(
                [r[key] for r in data if r['epsilon_us']==round(eps*1e6)]),1)[0]) for eps in EPS] for key in ['sv_m_s','sx_1ms_m']},
                tau_1ms_error_percent=100*(1-ratio[ii]), first_exit_seconds=edges[-1],
                exit_tolerances_percent=(100*np.array(TOLERANCES)).tolist(),
                max_edge_refinement_shift_s=float(np.max(abs(np.diff(edges,axis=0)))))


def variance_difference(on,off):
    # Paired independent blocks; the two orders are randomized within each pair.
    m=len(on)
    c=m/(m-1)
    influence=c*((on-on.mean())**2-(off-off.mean())**2)
    diff=influence.mean()
    radius=norm.ppf(.975)*influence.std(ddof=1)/np.sqrt(m)
    return [float(diff),float(diff-radius),float(diff+radius)]


def g3(run):
    rng=np.random.default_rng(SEED)
    times=np.linspace(-.003,.003,121)
    states=[run.advance(run.q,t) for t in times]
    expected=-np.sin([q[3] for q in states])
    forward=PchipInterpolator(times,expected)
    inverse=PchipInterpolator(expected,times,extrapolate=False)
    delay=.001
    # Local backaction evaluated at each jittered readout phase and propagated for a fixed lag.
    factors=np.array([LENGTH*run.gains(q,delay/100,100)[-1]*abs(np.cos(q[3])) for q in states])
    interpolate_gain=PchipInterpolator(times,factors)
    reference=factors[len(times)//2]*hbar*1e6/(2*run.omega*1e-4)
    calibration_rng=np.random.default_rng(np.random.SeedSequence([SEED, 1]))
    groups=[]
    raw={}
    for eps in EPS:
        usec=round(eps*1e6)
        # Chronological pairs get one shot of each type; common offsets cancel slow preparation drift.
        first_on=rng.integers(0,2,size=PAIRS).astype(bool)
        on=np.stack([first_on,~first_on],axis=1)
        jitter=rng.uniform(-.001,.001,PAIRS)
        indices=np.arange(PAIRS)
        col=np.where(first_on,0,1)
        sigma=run.omega*eps
        pointer=forward(jitter)+sigma*rng.normal(size=PAIRS)
        err=inverse(pointer)-jitter
        assert np.isfinite(err).all()
        z=err/eps
        baseline=rng.normal(size=(PAIRS,2))
        kick_noise=rng.normal(size=PAIRS)
        # Dedicated readout of the second instrument under matched, zero-impulse conditions.
        # Also synthesize a 20% RMS state-dependent fault on that dedicated channel.
        second_cal=calibration_rng.normal(size=(PAIRS,2))
        on_noise=second_cal[indices,col]
        off_noise=second_cal[indices,1-col]
        null=variance_difference(on_noise,off_noise)
        fault=variance_difference(1.2*on_noise,off_noise)
        rows=[dict(epsilon_us=usec,sd_ratio=float(z.std(ddof=1)),mean_normalized=float(z.mean()),
                   skew=float(skew(z,bias=False)),excess_kurtosis=float(kurtosis(z,bias=False)),
                   ks_p_N01=float(kstest(z,'norm').pvalue),normal_shape_p=float(normaltest(z).pvalue),
                   excess_kurtosis_SE_gaussian=float(np.sqrt(24/PAIRS)),
                   sham_difference_CI95=null,noise_fault_difference_CI95=fault,
                   first_on_fraction=float(first_on.mean()))]
        raw_fields={'first_on':first_on,'true_offset_s':jitter,'pointer_on':pointer,
                    'time_error_on_s':err,'second_control_chronological':second_cal}
        for k in (0,6):
            effect=interpolate_gain(jitter)*hbar*10**k/(2*sigma*reference)
            reading=baseline.copy()
            reading[indices,col]+=kick_noise*effect
            result=variance_difference(reading[indices,col],reading[indices,1-col])
            rows[0]['k'+str(k)]=dict(predicted=float(np.mean(effect**2)),estimate_CI95=result)
            raw_fields['second_k'+str(k)+'_chronological']=reading
        groups+=rows
        raw.update({str(usec)+'us_'+name:value for name,value in raw_fields.items()})
    np.savez_compressed(ROOT/'g3_trials.npz',**raw)
    return dict(n_pairs_per_resolution=PAIRS,seed=SEED,reference_second_noise_rms_m=reference,
                units_of_variance='squared reference_second_noise_rms_m',groups=groups)


if __name__=='__main__':
    with TemporaryDirectory() as tmp:
        lib,quad=build(Path(tmp))
        run=Run(lib)
        out=dict(g12=g1_g2(run,quad),g3=g3(run),v_m_s=run.v,mass_kg=1/run.invmass)
    (ROOT/'results.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
