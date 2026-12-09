"""Reproduce the arXiv v1 memory curve and compare with the small-splitting limit."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import subprocess
import sys
from urllib.request import urlopen

import numpy as np
from mpmath import mp

BASE_URL = "https://arxiv.org/src/2611.12971v1/anc/"
HASHES = {
    "exact.py": "77fed0b2896b10fa1a5d98e32492058f54e0c914790ffb96c39fa03d29821156",
    "fig_memory.py": "6aa43cfee72c919bf1fbd9638636513127f10c34c38ff297c1077873415860bf",
}

def verify_sources(folder):
    folder.mkdir(exist_ok=True, parents=True)
    for name, expected in HASHES.items():
        path = folder / name
        if path.is_file():
            body = path.read_bytes()
        else:
            with urlopen(BASE_URL + name, timeout=45) as response:
                body = response.read()
        if hashlib.sha256(body).hexdigest() != expected:
            raise ValueError(f"v1 checksum mismatch for {name}")
        if not path.exists():
            path.write_bytes(body)

def small_splitting_limit(tau, duration, bandwidth):
    # Gamma=1, alpha_bar=1, alpha_w=-tau/duration. Analytic limit of Eq. (15).
    g = mp.mpf("0.5")
    T = tau + duration
    slow, fast = mp.exp(-g*T), mp.exp(-bandwidth*T)
    amplitude = (bandwidth*slow - g*fast)/(bandwidth-g)
    derivative = g*bandwidth*(fast-slow)/(bandwidth-g)
    return (amplitude - T*derivative)**2 / (1 + g*bandwidth*T*T)

def write_rows(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(columns)
        writer.writerows(rows)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, default=Path("upstream"))
    parser.add_argument("--out", type=Path, default=Path("results"))
    options = parser.parse_args()
    src, out = options.source_dir.resolve(), options.out.resolve()
    verify_sources(src)
    out.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(src))
    from exact import run
    env = {**os.environ, "MPLBACKEND": "Agg"}
    for stem in ("exact", "fig_memory"):
        with (out / (stem + ".stdout.txt")).open("w") as log:
            subprocess.run([sys.executable, str(src / (stem + ".py"))],
                           cwd=out, env=env, stdout=log, check=True)
    mp.dps = 80
    bandwidth, delta = mp.mpf(10000), mp.mpf("1e-18")
    def evaluate(x, ratio, L):
        tau = x / L
        p, inserted, norm = run(mp.mpf(1), L, tau, ratio*tau, delta)
        return p, inserted, norm
    ratio = mp.mpf("0.1")
    rows, max_error = [], mp.mpf(0)
    for double_x in np.logspace(-2, 3, 61):
        x = mp.mpf(double_x)
        p, ins, norm = evaluate(x, ratio, bandwidth)
        tau = x / bandwidth
        independent = small_splitting_limit(tau, ratio*tau, bandwidth)
        max_error = max(max_error, abs(independent-p))
        rows.append([mp.nstr(y, 22) for y in (x, tau, ins, p, 1-ins, 1-p, p-ins, norm)])
    write_rows(out/"memory_curve.csv",
               ["tau0_over_tauc","tau0_Gamma","excited_initial","excited_selected",
                "decayed_initial","decayed_selected","witness_gain","conditional_norm"], rows)
    # A near zero has a |tau|^3 term. Multiplication by K^2 in the
    # normalization leaves an O(delta) correction to this limiting check.
    if max_error > mp.mpf("1e-15"):
        raise ArithmeticError("small-splitting check disagrees with the finite-splitting calculation")
    roots = []
    for ratio_text, bracket in [("0.1", ("1","2")), ("1", ("0.1","0.5"))]:
        ratio = mp.mpf(ratio_text)
        for bandwidth_int in [1000, 10000, 100000, 1000000]:
            L = mp.mpf(bandwidth_int)
            def gain(x):
                p, ins, _ = evaluate(x, ratio, L)
                return p-ins
            low, high = map(mp.mpf, bracket)
            if not gain(low)>0>gain(high):
                raise ArithmeticError("crossover outside sign bracket")
            for _ in range(95):
                mid = (low+high)/2
                if gain(mid)>0:
                    low=mid
                else:
                    high=mid
            roots.append([ratio_text, bandwidth_int, mp.nstr((low+high)/2,18)])
    write_rows(out/"crossovers.csv",["t_over_tau0","Lambda_over_Gamma","tau0_star_over_tauc"],roots)
    print("Maximum absolute difference from analytic small-splitting limit:", mp.nstr(max_error, 6))
    print("Data and original scripts' output in", out)

if __name__ == "__main__":
    main()
