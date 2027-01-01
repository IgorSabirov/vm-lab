"""Audit the QD release thresholds on the archived vm-lab BBN backgrounds.

    python qd_clock_baryons.py /path/to/cases

Requires NumPy and SciPy. The cases directory contains baseline/ and extra/,
each with canonical.json and plasma.npz from vm-lab run 44719756079.
The two release amplitudes apply to hypothetical instantaneous injections at
fixed photon temperature. Each time and baryon density comes from its own history.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.constants import G, c, elementary_charge, hbar
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq


C_NU = (7 / 8) * (4 / 11) ** (4 / 3)
AMPLITUDE = {"A": 19 / 144, "B": 5 / 36}
ZETA3 = 1.202056903159594
MEV_J = 1e6 * elementary_charge
HBARC_MEV_M = hbar * c / MEV_J
CHAIN_PER_PHOTON = np.pi**2 / (48 * ZETA3)
HASHES = {
    "baseline": ("01db1c6174d9343e8c8a1ad52a0af8e50d36537c", "7eca403c59f16288b36225df1fa4ce716afd354d"),
    "extra": ("ea52e0edf5038dcdfc84326b899bfa2033b01aca", "810d0a8f427d81927b0bcc0b757aff1744df93fe"),
}


def audit(folder):
    files = (folder / "canonical.json", folder / "plasma.npz")
    for path, digest in zip(files, HASHES[folder.name]):
        raw = path.read_bytes()
        assert hashlib.sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest() == digest
    h = json.loads(files[0].read_text())["history"]
    temp, a, time, H, nb = (np.asarray(h[k]) for k in
                            ("T_gamma_MeV", "scale_factor", "time_s", "H_s_inv", "n_b_cm3"))
    with np.load(files[1]) as p:
        photons = p["rho_gamma_MeV4"]
        active_end = 3 * p["rho_one_nu_MeV4"][-1] / photons[-1] / C_NU
        dark_end = p["rho_extra_MeV4"][-1] / photons[-1] / C_NU
    assert np.all(np.diff(temp) < 0) and np.all(np.diff(time) > 0)
    np.testing.assert_allclose(photons, np.pi**2 / 15 * temp**4, rtol=2e-15, atol=0)
    dilution = (a / a[-1])**4 * (photons / photons[-1])
    ng = 2 * ZETA3 / np.pi**2 * (temp / (100 * HBARC_MEV_M))**3
    eta = nb / ng
    np.testing.assert_allclose(eta * dilution**0.75, eta[-1], rtol=4e-15, atol=0)

    def curve(y):
        return PchipInterpolator(temp[::-1], y[::-1])

    d_of_t, age, eta_of_t = (curve(y) for y in (dilution, time, eta))
    events = {}
    for word, amplitude in AMPLITUDE.items():
        target = 0.30 * C_NU / amplitude
        release = brentq(lambda t: d_of_t(t) - target, 0.14, 0.18, xtol=1e-15)
        events[word] = {"T_keV": 1e3 * release, "time_s": float(age(release)),
                        "eta": float(eta_of_t(release)),
                        "chains_per_baryon": CHAIN_PER_PHOTON / float(eta_of_t(release))}
    rate = float(np.exp(np.interp(0.0, np.log(temp[::-1]), np.log(H[::-1]))))
    results = {"H_s_inv_at_1_MeV": rate, "events": events,
               "window_s": events["A"]["time_s"] - events["B"]["time_s"],
               "eta_end": eta[-1], "N_active_end": active_end, "N_dr_end": dark_end,
               "N_gap_late_for_release_at_158_keV": float(d_of_t(.158)) *
               (AMPLITUDE["B"] - AMPLITUDE["A"]) / C_NU}
    if folder.name == "baseline":
        # Diagnostic at fixed temperature: add each release to the same external
        # background, ignoring any depletion of its parent component.
        rho_total_si = 3 * H**2 * c**2 / (8 * np.pi * G)
        rho_gamma_si = photons * MEV_J / HBARC_MEV_M**3
        ratio = float(curve(rho_total_si / rho_gamma_si)(0.160))
        results["rho_total_over_gamma_at_160_keV"] = ratio
        results["instantaneous_additive_H_B_over_H_A_minus_one"] = (
            np.sqrt((ratio + AMPLITUDE["B"]) / (ratio + AMPLITUDE["A"])) - 1)
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", type=Path)
    cases = parser.parse_args().cases
    print(json.dumps({name: audit(cases / name) for name in HASHES}, indent=2))
