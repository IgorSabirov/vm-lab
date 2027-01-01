"""Compare injection thresholds for the extra and baseline histories in vm-lab PR 266.

Run with Python 3.10+ and SciPy: python compare_thresholds.py dr_history.csv
Temperature is in MeV in the input. Thresholds below are printed in keV.
"""

import argparse
import csv
import math
from pathlib import Path

from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import brentq


C_NU = (7 / 8) * (4 / 11) ** (4 / 3)
R_RELEASE = {"A": 19 / 144, "B": 5 / 36}


def thresholds(temperature, dilution, target):
    intervals = [i for i, (a, b) in enumerate(zip(dilution, dilution[1:]))
                 if (a - target) * (b - target) < 0]
    if len(intervals) != 1:
        raise ValueError(f"Expected one strict crossing of {target}, found {intervals}")
    i, = intervals
    hot, cool = temperature[i:i + 2]
    lo, hi = dilution[i:i + 2]
    w = (target - lo) / (hi - lo)
    t, d = temperature[::-1], dilution[::-1]

    def root(curve):
        return brentq(lambda temp: curve(temp) - target, cool, hot, xtol=1e-15)

    return i, {
        "linear logT": math.exp(math.log(hot) + w * (math.log(cool) - math.log(hot))),
        "linear T": hot + w * (cool - hot),
        "PCHIP": root(PchipInterpolator(t, d)),
        "cubic spline": root(CubicSpline(t, d)),
        "PCHIP every other row, phase 0": root(PchipInterpolator(t[::2], d[::2])),
        "PCHIP every other row, phase 1": root(PchipInterpolator(t[1::2], d[1::2])),
    }


def compare(path):
    groups = {"extra": [], "baseline": []}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            case = row.pop("case")
            assert int(row.pop("index")) == len(groups[case])
            groups[case].append({k: float(v) for k, v in row.items()})

    roots = {}
    common = {}
    for case, rows in groups.items():
        t = [r["T_gamma_MeV"] for r in rows]
        assert all(hot > cool for hot, cool in zip(t, t[1:]))
        last = rows[-1]
        a_end = last["scale_factor"]
        g_end = last["rho_gamma_MeV4"]
        d = [(r["scale_factor"] / a_end)**4 * (r["rho_gamma_MeV4"] / g_end)
             for r in rows]
        if case == "extra":
            ratios = [r["rho_extra_MeV4"] / r["rho_gamma_MeV4"] for r in rows]
            residual = max(abs(x - ratios[-1] / r) for x, r in zip(d, ratios))
            assert residual < 2e-15
            print(f"max |D - R_end/R| = {residual:.3e}")
        nd = last["rho_extra_MeV4"] / g_end / C_NU
        na = 3 * last["rho_one_nu_MeV4"] / g_end / C_NU
        print(f"{case}: N_dr={nd:.10f}, N_active={na:.10f}, N_total={na+nd:.10f}")
        common[case] = PchipInterpolator(t[::-1], d[::-1])
        j = min(range(len(t)), key=lambda i: abs(math.log(t[i] / 0.1)))
        print(f"nearest to 0.1 MeV: T={t[j]:.9f}, D={d[j]:.10f}")
        for word, amplitude in R_RELEASE.items():
            target = 0.30 * C_NU / amplitude
            i, values = thresholds(t, d, target)
            roots[case, word] = values
            print(f"{word}: rows {i}, {i+1}, T={t[i]:.9f}, {t[i+1]:.9f} MeV; "
                  f"Delta N_dr={amplitude*d[i]/C_NU:.9f}, {amplitude*d[i+1]/C_NU:.9f}")
            for method, value in values.items():
                print(f"  {method:32} {1000*value:.8f} keV")

    for word in R_RELEASE:
        print(f"{word}: T_extra - T_baseline (eV)")
        for method, value in roots["extra", word].items():
            print(f"  {method:32} {1e6*(value-roots['baseline', word][method]):+.5f}")
    for t in [0.20, 0.163325, 0.154186, 0.15, 0.10, 0.03]:
        de, db = (float(common[case](t)) for case in ("extra", "baseline"))
        print(f"T={t:.6f} MeV  D_extra={de:.10f}  D_baseline={db:.10f}  diff={de-db:+.3e}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("history", type=Path)
    compare(parser.parse_args().history)
