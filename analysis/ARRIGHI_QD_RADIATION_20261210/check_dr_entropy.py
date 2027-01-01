"""Read dr_history.csv and audit both BBN backgrounds with Python's standard library.

    python check_dr_entropy.py
    python check_dr_entropy.py --export /path/to/cases

The optional export reads the four original vm-lab inputs (requires NumPy).
Origin: IgorSabirov/vm-lab @ d503ee0f1f89c99c8560803dc46277d544ef15ba
Directory: reproductions/BBN_COSMO_20261120/results/44719756079/cases
All thermodynamic quantities use natural units, T in MeV, rho and p in MeV^4.
rho_one_nu is one species including its antiparticle. Scale factor is dimensionless.
Neff_stored is the original background diagnostic; the density-based late definition
is compared only after electron-positron annihilation. No BBN/CMB fit is performed.
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path


ORIGINALS = {
    "extra": ("ea52e0edf5038dcdfc84326b899bfa2033b01aca", "810d0a8f427d81927b0bcc0b757aff1744df93fe"),
    "baseline": ("01db1c6174d9343e8c8a1ad52a0af8e50d36537c", "7eca403c59f16288b36225df1fa4ce716afd354d"),
}
HEADERS = ("case", "index", "T_gamma_MeV", "scale_factor", "rho_gamma_MeV4",
           "rho_one_nu_MeV4", "rho_extra_MeV4", "p_extra_MeV4", "Neff_stored")
C_NU = (7 / 8) * (4 / 11) ** (4 / 3)


def export_originals(root, output):
    import numpy as np

    with output.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(HEADERS)
        for case, hashes in ORIGINALS.items():
            inputs = (root / case / "canonical.json", root / case / "plasma.npz")
            for path, expected in zip(inputs, hashes):
                raw = path.read_bytes()
                assert hashlib.sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest() == expected
            hist = json.loads(inputs[0].read_text())["history"]
            with np.load(inputs[1]) as p:
                for i, (temp, a) in enumerate(zip(hist["T_gamma_MeV"], hist["scale_factor"], strict=True)):
                    writer.writerow([case, i, temp, a, *(p[k][i] for k in HEADERS[4:8]), p["Neff"][i]])


def audit(table):
    cases = {case: [] for case in ORIGINALS}
    with table.open(newline="") as stream:
        for row in csv.DictReader(stream):
            case = row.pop("case")
            assert int(row.pop("index")) == len(cases[case])
            cases[case].append({k: float(v) for k, v in row.items()})
    results = {}
    for name, rows in cases.items():
        assert len(rows) == 512
        first, last = rows[0], rows[-1]
        a0, d0 = first["scale_factor"], first["rho_extra_MeV4"]
        assert all(r["T_gamma_MeV"] > s["T_gamma_MeV"] and r["scale_factor"] < s["scale_factor"]
                   for r, s in zip(rows, rows[1:]))
        assert all(abs(r["p_extra_MeV4"] - r["rho_extra_MeV4"] / 3) <= 1e-14 * r["rho_extra_MeV4"]
                   for r in rows)
        if d0:
            drift = max(abs((r["scale_factor"]/a0)**4 * (r["rho_extra_MeV4"]/d0) - 1) for r in rows)
            assert drift < 1e-12
        else:
            assert all(r["rho_extra_MeV4"] == 0 for r in rows)
            drift = None
        gamma = last["rho_gamma_MeV4"]
        n_dr = last["rho_extra_MeV4"] / gamma / C_NU
        n_active = 3 * last["rho_one_nu_MeV4"] / gamma / C_NU
        assert abs(n_dr + n_active - last["Neff_stored"]) < 1e-12
        results[name] = dict(r_initial=d0 / first["rho_gamma_MeV4"], r_final=last["rho_extra_MeV4"] / gamma,
                             photon_aT_gain=last["scale_factor"]*last["T_gamma_MeV"]/(a0*first["T_gamma_MeV"]),
                             max_relative_a4rho_drift=drift, N_dr=n_dr, N_active=n_active,
                             N_total=n_dr+n_active, N_stored=last["Neff_stored"])
    results["delta_N_total"] = results["extra"]["N_total"] - results["baseline"]["N_total"]
    print(json.dumps(results, indent=2, allow_nan=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, default=Path(__file__).with_name("dr_history.csv"))
    parser.add_argument("--export", type=Path, metavar="ORIGINAL_CASES_DIRECTORY")
    args = parser.parse_args()
    if args.export:
        export_originals(args.export, args.csv)
    audit(args.csv)
