"""Charge-matched spherical Cauchy experiments in Minkowski space, M=v=1."""
import csv
import json
import os
import platform
from pathlib import Path
from time import perf_counter

import numpy as np
import scipy
from scipy.optimize import brentq

EPS = 1.5
W = 0.22331315034227964
H = np.sqrt(1 - W**2)
BG = EPS / H**2
B = BG - 1
X = brentq(lambda x: 1 / np.tanh(x) - 1 / x - B * (1 + 1 / x), 0.001, 60)
R = X / H
OUT = Path("output")


def amp(r):
    x = H * r
    inside = x <= X
    f = np.empty_like(x)
    f[0] = X / np.sinh(X)
    idx = inside & (x > 0)
    f[idx] = f[0] * np.sinh(x[idx]) / x[idx]
    f[~inside] = BG - B * (R / r[~inside]) * np.exp(X - x[~inside])
    return f


def ramp(x, width):
    if width == 0:
        return np.maximum(x, 0)
    return np.maximum(x - width, 0) + np.clip(x + width, 0, 2 * width)**2 / (4 * width)


def evolve(n, scale, box=100, width=0., compensate=True, end=24, record=True, cfl=.42, sample=None):
    dr = R / (n + .5)
    r = np.arange(1 + round(box / dr)) * dr
    inner = r[1:-1]
    steps_per_unit = int(np.ceil(1 / (cfl * dr)))
    dt = 1 / steps_per_unit
    f = np.full_like(r, BG) if scale == 0 else amp(r / scale)
    reference = amp(r)
    shell = np.where((r > 50) & (r < 65), np.sin(np.pi * (r - 50) / 15)**4, 0.)
    integrate = lambda a: np.trapezoid(4 * np.pi * r*r * a, dx=dr)
    delta_nu = 0.
    if compensate and scale != 0:
        delta_nu = W * integrate((reference-f)*(reference+f)) / integrate(shell*f*f)
    y = (r * (f - BG)).astype(complex)
    vel = 1j * (W*y + r * delta_nu * shell * f)
    y[[0,-1]] = 0
    vel[[0,-1]] = 0
    mid_r = (r[:-1] + r[1:]) / 2

    def acc(z, carrier):
        # y = r(Phi - carrier). The homogeneous rotating solution is exact.
        phi = carrier + z[1:-1] / inner
        a = np.abs(phi)
        above = (a > 1).astype(float) if width == 0 else np.clip((a - 1 + width)/(2*width), 0, 1)
        # F(Phi)=Phi-eps*H*Phi/|Phi|. No division at an amplitude zero.
        phase = phi / np.where(a > 0, a, 1)
        force = (z[1:-1] / inner) - EPS * (above * phase - carrier / BG)
        return (z[2:] - 2*z[1:-1] + z[:-2]) / dr**2 - inner * force

    def observe(t):
        carrier = BG * np.exp(1j * W * t)
        phi = np.empty_like(y)
        pi = np.empty_like(y)
        phi[1:] = carrier + y[1:] / r[1:]
        pi[1:] = 1j * W * carrier + vel[1:] / r[1:]
        phi[0], pi[0] = (4*phi[1]-phi[2])/3, (4*pi[1]-pi[2])/3
        if sample is not None:
            sample(t, r, phi, pi)
        a = np.abs(phi)
        density = 2 * np.imag(phi.conj()*pi)
        roots = np.flatnonzero((a[1:] > 1) != (a[:-1] > 1))
        crossings = r[roots] + dr * (1-a[roots]) / (a[roots+1]-a[roots])
        vdiff = (a-BG)*(a+BG) - 2*EPS*(ramp(a-1,width) - (BG-1))
        energy = integrate((np.abs(pi)-W*BG)*(np.abs(pi)+W*BG) + vdiff)
        energy += 4*np.pi*dr*np.sum(mid_r**2 * np.abs(np.diff(phi)/dr)**2)
        charge = integrate(density - 2*W*BG**2)
        j = round(20 / dr)
        grad = (phi[j+1] - phi[j-1]) / (2*dr)
        area = 4*np.pi*r[j]**2
        row = dict(t=t, core=float(a[0]), central_charge=float(density[0]),
                   crossings=list(crossings), E_exc=energy, Q_exc=charge,
                   flux_radius=r[j], energy_flux=-2*area*np.real(pi[j].conj()*grad),
                   charge_flux=-2*area*np.imag(phi[j].conj()*grad))
        return row, a, density

    a0 = acc(y, BG)
    history = []
    profiles = []
    previous_center = abs(f[0])
    first_filling = None
    for step in range(end * steps_per_unit + 1):
        # Even regular Phi at the origin, with O(dr^4) center extrapolation.
        if scale and first_filling is None:
            center = abs(BG*np.exp(1j*W*step*dt) + (4*y[1]-y[2]/2)/(3*dr))
            if previous_center < 1 <= center:
                first_filling = dt*(step-1 + (1-previous_center)/(center-previous_center))
            previous_center = center
        if step % steps_per_unit == 0 and record:
            t = step // steps_per_unit
            row, a, density = observe(t)
            history.append(row)
            if t in (0, 8, 16, 24):
                stride = max(1, round(.15/dr))
                profiles.extend((t, r[j], a[j], density[j]) for j in range(0, len(r), stride))
        if step == end * steps_per_unit:
            break
        vel[1:-1] += .5 * dt * a0
        y[1:-1] += dt * vel[1:-1]
        a0 = acc(y, BG * np.exp(1j * W * (step+1)*dt))
        vel[1:-1] += .5 * dt * a0
    return dict(n=n, dr=dr, dt=dt, box=r[-1], scale=scale, width=width, compensation=delta_nu,
                compensated=compensate, cfl=cfl, first_core_filling=first_filling, history=history), profiles


def main():
    OUT.mkdir(exist_ok=True)
    cases = [(n, scale, 100, 0., True, .42) for n in (64,128,256) for scale in (.97, 1., 1.03)]
    cases += [(256,0.,100,0.,False,.42), (256,.97,120,0.,True,.42),
              (256,1.03,120,0.,True,.42), (256,.97,100,0.,False,.42),
              (256,1.03,100,0.,False,.42)]
    cases += [(256,scale,100,width,True,.42) for width in (.01,.005) for scale in (.97,1.03)]
    cases += [(256,scale,100,0.,True,.21) for scale in (.97,1.03)]
    cases += [(n,scale,100,0.,True,.42) for n in (512,1024) for scale in (.97,1.,1.03)]
    cases += [(n,scale,100,.005,True,.42) for n in (512,1024) for scale in (.97,1.03)]
    tic = perf_counter()
    evolve(128,.97,end=2,record=False)
    calibration = perf_counter() - tic
    units = sum((n/128)**2 * (box/100) * (.42/cfl) * 24/2 for n, _, box, _, _, cfl in cases)
    forecast = calibration * units
    timing = dict(calibration_seconds=calibration, forecast_seconds=forecast,
                  forecast_range_seconds=[.5*forecast,2*forecast], basis="grid points times number of steps; 2-unit n=128 sample")
    print(json.dumps(timing),flush=True)
    tic = perf_counter()
    results = []
    with (OUT / "profiles.csv").open("w",newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["case","Mt","Mr","amplitude","charge_density"])
        for case_id, (n, scale, box, width, compensate,cfl) in enumerate(cases):
            run, profiles = evolve(n,scale,box,width,compensate,cfl=cfl)
            run["case"] = case_id
            results.append(run)
            writer.writerows((case_id,*row) for row in profiles)
            final = run["history"][-1]
            print(case_id,n,scale,final["core"],final["crossings"],flush=True)
    timing["matrix_seconds"] = perf_counter() - tic
    timing["actual_over_forecast"] = timing["matrix_seconds"]/forecast
    payload = dict(source=os.getenv("GITHUB_SHA"), python=platform.python_version(),
                   numpy=np.__version__, scipy=scipy.__version__, machine=platform.machine(),
                   timing=timing, runs=results)
    (OUT / "dynamics.json").write_text(json.dumps(payload, allow_nan=False,indent=1)+"\n")
    uniform = results[9]["history"]
    assert all(abs(row["core"]-BG)<1e-10 and abs(row["Q_exc"])<1e-7 for row in uniform)
    for run in results:
        if run["scale"] and run["compensated"]:
            base = next(s for s in results if s["n"]==run["n"] and s["scale"]==1)
            assert abs(run["history"][0]["Q_exc"] - base["history"][0]["Q_exc"])<1e-6

if __name__ == "__main__":
    main()
