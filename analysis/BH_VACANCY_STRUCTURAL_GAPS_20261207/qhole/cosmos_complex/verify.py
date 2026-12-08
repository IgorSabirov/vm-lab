"""COSMOS/Einstein--Klein--Gordon regression on proper-time slices (M=1)."""
import argparse
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import time

import numpy as np
import scipy
from scipy.integrate import solve_ivp

OMEGA = 0.22331315034227964
FB = 1.5 / (1 - OMEGA**2)
# Hold-out values from the attached independent calculation, in #253 units.
ANCHORS = {"re": FB, "rho": 0.8804905123506502, "px": -0.6319060855440434,
           "q": 1.113165196163294}
H0 = {0.1: 0.1713174939841862, 0.23: 0.259815843653827}
FLRW_KEYS = ("re", "im", "dre", "dim", "ax", "H")
WAVE_KEYS = ("re", "dre", "ax", "ay", "H")


def fld_rhs(t, y, coupling):
    x, b, u, v, a, H = y
    f = math.hypot(x, b)
    force = 1 if f <= 1 else 1 - 1.5/f
    return [u, v, -3*H*u-force*x, -3*H*v-force*b, a*H, -coupling*(u*u+v*v)]


def reference(rhs, y0, times, coupling):
    result = solve_ivp(rhs, (0., times[-1]), y0, args=(coupling,), t_eval=times,
                       method="DOP853", rtol=2e-13, atol=2e-14)
    if not result.success:
        raise RuntimeError(result.message)
    return result.y


def wave_rhs(t, y, coupling):
    # Phi=b(t) exp(i k x), g_ii=(ax^2, ay^2, ay^2), lapse=1.
    # Homogeneous diagonal stress with nonzero anisotropic pressure.
    b, u, ax, ay, hx, hy = y
    k_phys = 2*math.pi/(8*ax)
    grad = (k_phys*b)**2
    theta = hx + 2*hy
    pot = b*b                         # this test stays below the kink
    return [u, -theta*u-(1+k_phys*k_phys)*b, ax*hx, ay*hy,
            -theta*hx+coupling*(pot+2*grad), -theta*hy+coupling*pot]


def kink_reference(times, width):
    # Homogeneous rotating slice with inward radial velocity. The sharp
    # reference restarts the integrator exactly at its first downward crossing.
    f, u, alpha = 1.12, -0.7, 0.1
    y0 = [f, 0., u, OMEGA*f, 1., math.sqrt(alpha*(u*u+(OMEGA*f)**2+f*f-3*(f-1))/3)]

    def rhs(t, y, branch):
        x,b,dx,db,a,H = y
        r = math.hypot(x,b)
        slope = branch if width==0 else np.clip((r-1+width)/(2*width),0.,1.)
        F = 1-1.5*slope/r
        return [dx,db,-3*H*dx-F*x,-3*H*db-F*b,a*H,-alpha*(dx*dx+db*db)]

    def crossing(t, y):
        return math.hypot(y[0], y[1])-1
    crossing.terminal = True
    crossing.direction = -1
    opts = dict(method="DOP853",rtol=2e-13,atol=2e-14,dense_output=True)
    first = solve_ivp(lambda t,y:rhs(t,y,1), (0.,times[-1]), y0,
                      events=crossing if width==0 else None, **opts)
    require(first.success,first.message)
    if width:
        return first.sol(times)
    require(len(first.t_events[0])==1,"missing sharp reference interface")
    tc = first.t_events[0][0]
    second = solve_ivp(lambda t,y:rhs(t,y,0),(tc,times[-1]),first.y_events[0][0],**opts)
    require(second.success and np.max(np.hypot(*second.y[:2,1:]))<1.,"unexpected recrossing")
    return np.column_stack([first.sol(t) if t<=tc else second.sol(t) for t in times])


def execute(exe, directory, label, mode, alpha, dt, steps, nx, phase=0, width=0):
    path = directory/(label+".csv")
    subprocess.run([str(exe), mode, str(alpha), str(dt), str(steps), str(nx),
                    str(phase), str(width), str(path)], check=True, stdout=subprocess.DEVNULL)
    values = np.genfromtxt(path, names=True, delimiter=",")
    if any(not np.isfinite(values[k]).all() for k in values.dtype.names):
        raise ValueError(f"{label}: nonfinite series")
    return values


def peak(series):
    return float(np.max(np.abs(series)))


def require(condition, text):
    if not condition:
        raise ValueError(text)


def run(exe, directory):
    stepsizes = (0.08, 0.04, 0.02)
    grids = (8, 16, 32)
    start = time.perf_counter()
    execute(exe, directory, "calibration", "flrw", .1, .04, 40, 4)
    calibration = time.perf_counter()-start
    # All planned physics cases below, weighted by the number of evolved vertices.
    work = 2*sum(round(8/dt) for dt in stepsizes)*5 + 2*200*5
    work += 3*320*5
    work += sum(round(1.6/.02)*(nx+1) for nx in grids)
    estimate = calibration*work/(40*5)
    timing = {"calibration_seconds": calibration, "estimated_seconds": estimate,
              "range_seconds": [estimate*.35, estimate*3.] }
    (directory/"forecast.json").write_text(json.dumps(timing, indent=2)+"\n")
    print("Pre-run forecast",timing,flush=True)
    start = time.perf_counter()
    flrw, waves, saved = {}, {}, None
    for alpha in H0:
        errors = []
        for dt in stepsizes:
            label = f"flrw_{alpha}_{dt}"
            v = execute(exe, directory, label, "flrw", alpha, dt, round(8/dt), 4)
            truth = reference(fld_rhs, [FB,0.,0.,OMEGA*FB,1.,H0[alpha]], v["t"], alpha)
            err = max(peak(v[k]-r) for k,r in zip(FLRW_KEYS,truth))
            drift = peak(v["a3q"]/v["a3q"][0]-1.)
            flrw[label] = {"max_state_error": err, "max_rel_comoving_charge_drift": drift,
                           "max_abs_Ham": peak(v["Ham_max"]), "max_abs_Mom":peak(v["Mom_max"]),
                           "a_final": float(v["ax"][-1]), "H_final":float(v["H"][-1]),
                           "f_final":float(np.hypot(v["re"][-1],v["im"][-1]))}
            errors.append(err)
            require(all(abs(v[k][0]-n)<3e-13 for k,n in {**ANCHORS,"H":H0[alpha]}.items()),label+" anchors")
            require(peak(v["mod_spread"])<1e-11 and peak(v["ax"]-v["ay"])<1e-11,label+" homogeneity")
            require(peak(v["Mom_max"])<1e-11,label+" momentum")
            if dt == .02:
                require(err<2e-7 and drift<2e-7 and peak(v["Ham_max"])<2e-8,label+" tolerance")
            if dt == .04 and alpha==.1:
                saved=v
        orders=np.log2(np.array(errors[:-1])/errors[1:])
        require(min(orders)>3.5, f"FLRW convergence {orders}")
        flrw[f"orders_{alpha}"]=orders.tolist()

    phase=.71
    v=execute(exe,directory,"phase_rotated","flrw",.1,.04,200,4,phase=phase)
    z=lambda d: d["re"]+1j*d["im"]
    phase_err=peak(z(v)-np.exp(1j*phase)*z(saved))
    invariant_err=max(peak(v[key]-saved[key]) for key in ("ax","H","rho","px","a3q"))
    require(max(phase_err,invariant_err)<2e-11,"global phase covariance")

    v=execute(exe,directory,"flat_rotator","flrw",0.,.04,200,4)
    flat_err=peak(z(v)-FB*np.exp(1j*OMEGA*v["t"]))
    require(flat_err<2e-7 and peak(v["H"])<1e-13,"flat test-field/decoupling")

    k=2*math.pi/8.
    Hwave=math.sqrt(.1*(1+k*k)*.72**2/3)
    wave_errors=[]
    for nx in grids:
        v=execute(exe,directory,f"wave_{nx}","wave",.1,.02,80,nx)
        ref=reference(wave_rhs,[.72,0,1,1,Hwave,Hwave],v["t"],.1)
        targets=(*ref[:4],(ref[4]+2*ref[5])/3)
        err=max(peak(v[k]-r) for k,r in zip(WAVE_KEYS,targets))
        ham=peak(v["Ham_max"])
        waves[str(nx)]={"max_state_error":err,"max_abs_Ham":ham,
                        "ax_minus_ay_final":float(v["ax"][-1]-v["ay"][-1])}
        require(peak(v["mod_spread"])<1e-9 and peak(v["Mom_max"])<1e-9,"wave symmetry")
        wave_errors.append(err)
    orders=np.log2(np.array(wave_errors[:-1])/wave_errors[1:])
    require(min(orders)>3.4 and wave_errors[-1]<2e-5, f"wave convergence {orders} {wave_errors}")
    require(waves["32"]["max_abs_Ham"]<waves["8"]["max_abs_Ham"]/100,"Hamiltonian refinement")
    crossing_runs, endpoint_errors = {}, []
    for width in (.08,.04,.02):
        v=execute(exe,directory,f"kink_{width}","crossing",.1,.0025,320,4,width=width)
        smooth=kink_reference(v["t"],width)
        sharp=kink_reference(np.array([0.,v["t"][-1]]),0.)
        states=np.array([v[key] for key in FLRW_KEYS])
        err=peak(states-smooth)
        delta=peak(states[:,-1]-sharp[:,-1])
        crossing_runs[str(width)]={"max_smoothed_state_error":err,"sharp_endpoint_error":delta}
        endpoint_errors.append(delta)
        require(err<3e-5 and np.hypot(v["re"][-1],v["im"][-1])<1.-width,"cusp passage")
    kink_orders=np.log2(np.array(endpoint_errors[:-1])/endpoint_errors[1:])
    require(min(kink_orders)>1.5,"smoothed-to-sharp endpoint refinement")
    elapsed=time.perf_counter()-start
    timing.update(actual_seconds=elapsed, inside_forecast=timing["range_seconds"][0]<=elapsed<=timing["range_seconds"][1])
    return {"flrw":flrw, "plane_wave":waves, "wave_orders":orders.tolist(),
            "kink_passage":crossing_runs, "kink_orders":kink_orders.tolist(),
            "phase_state_error":phase_err, "phase_observables_error":invariant_err,
            "flat_state_error":flat_err, "timing":timing, "python":platform.python_version(),
            "scipy":scipy.__version__,"numpy":np.__version__,"threads":os.getenv("OMP_NUM_THREADS","unspecified"),
            "head":os.getenv("GITHUB_SHA"),"actions_run":os.getenv("GITHUB_RUN_ID")}


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("binary",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    result=run(args.binary.resolve(),args.output)
    (args.output/"receipt.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))
