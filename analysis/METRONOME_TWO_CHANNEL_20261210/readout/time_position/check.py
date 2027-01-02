"""Local clock readout on the running three-pendulum model (Linux, C++17, NumPy, SciPy)."""
import csv
import ctypes
import json
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.constants import hbar
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parent
ORBIT = json.loads((ROOT / 'orbit.json').read_text())
RADIUS = ORBIT['radius_m']
PERIOD = ORBIT['period_s']
LENGTH = 0.025  # tangential coordinate in the frame of A's pivot
PTR = ctypes.POINTER(ctypes.c_double)


def ptr(values):
    return values.ctypes.data_as(PTR)


def compute(library, step, calibration):
    def propagate(state, duration):
        result = np.asarray(state, dtype='d').copy()
        n = max(1, int(np.ceil(abs(duration) / step)))
        library.advance(ptr(result), RADIUS, 0, duration / n, n, n, None)
        return result

    initial = ORBIT['state_at_A_turn']
    crossing = brentq(lambda t: propagate(initial, t)[3], .1 * PERIOD, .4 * PERIOD, xtol=1e-15)
    state = propagate(initial, crossing)
    assert abs(state[3]) < 1e-12 and state[9] < 0
    angular_speed = abs(state[9])
    speed = LENGTH * angular_speed
    phase_rate_fd = abs((np.sin(propagate(state, 1e-6)[3]) -
                         np.sin(propagate(state, -1e-6)[3])) / 2e-6)
    assert abs(phase_rate_fd / angular_speed - 1) < 1e-8

    mass = np.empty((6, 6))
    force = np.empty(6)
    library.matrices(ptr(state), RADIUS, ptr(mass), ptr(force))
    unit = np.array([0., 0., 0., 1., 0., 0.])
    velocity_per_unit_kick = np.linalg.solve(mass, unit)
    inertia = 1 / velocity_per_unit_kick[3]
    effective_mass = inertia / LENGTH**2

    def displacement_gain(delay):
        plus, minus = state.copy(), state.copy()
        plus[6:] += velocity_per_unit_kick * calibration
        minus[6:] -= velocity_per_unit_kick * calibration
        return (propagate(plus, delay)[:6] - propagate(minus, delay)[:6]) / (2 * calibration)

    records = []
    for delay in (0., .0001, .0005, .001, .002, .005, .01, .05):
        gain = displacement_gain(delay)
        for eps in (1e-4, 5e-5):
            # Gaussian probe of F=-sin(theta_A), local unbiased estimator at crossing.
            sigma = angular_speed * eps
            momentum_rms = hbar / (2 * sigma)
            dx = abs(gain[3]) * LENGTH * momentum_rms
            dv = velocity_per_unit_kick[3] * LENGTH * momentum_rms
            product_mass = hbar / (2 * speed * eps * dv)
            assert abs(product_mass / effective_mass - 1) < 1e-12
            records.append(dict(delay_s=delay, timestamp_error_s=eps, sigma_pointer=sigma,
                                momentum_kick_rms_Js=momentum_rms,
                                A_arc_excess_rms_m=dx, A_arc_velocity_excess_rms_m_s=dv,
                                board_y_excess_rms_m=abs(gain[1])*momentum_rms,
                                B_angle_excess_rms_rad=abs(gain[4])*momentum_rms,
                                C_angle_excess_rms_rad=abs(gain[5])*momentum_rms,
                                response_over_short_time_limit=float(gain[3]*inertia/delay) if delay else None))
    return dict(crossing_s=crossing, period_s=PERIOD, angular_speed_rad_s=angular_speed,
                speed_m_s=speed, inertia_kg_m2=inertia, effective_mass_kg=effective_mass,
                illustration_t_error_s=1e-4, illustration_velocity_upper_m_s=1e-6,
                illustration_mass_bound_kg=hbar/(2*speed*1e-4*1e-6)), records


def main():
    with TemporaryDirectory() as folder:
        binary = Path(folder) / 'dynamics.so'
        subprocess.run(['g++','-O2','-std=c++17','-fPIC','-shared',str(ROOT / 'dynamics.cpp'),'-o',str(binary)],check=True)
        lib = ctypes.CDLL(str(binary))
        lib.advance.argtypes = [PTR, ctypes.c_double, ctypes.c_int, ctypes.c_double,
                                ctypes.c_int, ctypes.c_int, PTR]
        lib.matrices.argtypes = [PTR, ctypes.c_double, PTR, PTR]
        base, rows = compute(lib, 2e-5, 2e-9)
        report, fine = compute(lib, 1e-5, 1e-9)
        assert abs(report['effective_mass_kg'] / base['effective_mass_kg'] - 1) < 1e-9
        assert abs(report['speed_m_s'] / base['speed_m_s'] - 1) < 1e-8
        max_rel = max(abs(a['A_arc_excess_rms_m']/b['A_arc_excess_rms_m'] - 1)
                      for a,b in zip(rows, fine) if b['delay_s'])
        assert max_rel < 2e-6
        report['max_relative_change_arc_on_refinement'] = max_rel
    with (ROOT / 'records.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fine[0].keys())
        writer.writeheader()
        writer.writerows(fine)
    (ROOT / 'summary.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report, indent=2))
    print([row for row in fine if row['delay_s']==.001])


if __name__ == '__main__':
    main()
