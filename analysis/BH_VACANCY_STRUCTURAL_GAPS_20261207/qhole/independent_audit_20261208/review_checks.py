"""Reproduce the shell quadrature comparison and summarize the archived phase replay."""
import argparse
import hashlib
import json
from itertools import product
from math import isclose, log2, sqrt
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.optimize import brentq

import reproduce as audit


HERE = Path(__file__).resolve().parent
QHOLE = HERE.parent
ARCHIVE = QHOLE / "inverse_controls/results/f5da3f203ddc2300775653b42d49e4006d8176e7/phase_split.json"


def read_json(path):
    return json.loads(path.read_bytes())


def phase_summary():
    derived = read_json(HERE / "PHASE_DATA.json")
    original = read_json(ARCHIVE)
    archive_bytes = ARCHIVE.read_bytes()
    git_blob = hashlib.sha1(b"blob " + str(len(archive_bytes)).encode() + b"\0" + archive_bytes).hexdigest()
    assert derived["source"]["blob"] == git_blob
    assert derived["component_order"] == original["component_order"] == ["amplitude", "phase", "unassigned_at_zero"]
    assert derived["normalization"] == original["normalization"]

    cases = []
    expected_cases = set(product(("compressed", "expanded"), (512, 1024), (0, 0.005)))
    expected_samples = set(product(range(25), (4, 16)))
    ratio_inputs = {}
    for case, raw in zip(derived["cases"], original["cases"], strict=True):
        assert all(case[k] == raw[k] for k in ("branch", "n", "width", "scale", "max_archive_difference"))
        expected_cases.remove((case["branch"], case["n"], case["width"]))
        samples = {}
        errors = []
        for row, source_row in zip(case["rows"], raw["rows"], strict=True):
            assert {k: v for k, v in row.items() if k != "spatial_phase_fraction"} == source_row
            key = row["t"], row["requested_radius"]
            assert key not in samples
            total = sum(row["spatial"])
            assert total > 0
            fraction = row["spatial"][1] / total
            assert isclose(fraction, row["spatial_phase_fraction"], rel_tol=2e-15, abs_tol=1e-15)
            samples[key] = row
            errors.extend((row["spatial_sum_error"], row["temporal_sum_error"]))
        assert samples.keys() == expected_samples
        assert max(errors) == case["max_sum_error"] and case["max_archive_difference"] == 0
        row = samples[24, 16]
        total = sum(row["spatial"])
        phase = row["spatial"][1]
        cases.append(dict(branch=case["branch"], n=case["n"], width=case["width"], scale=case["scale"],
                          row_count=len(samples), max_sum_error=max(errors),
                          max_archive_difference=case["max_archive_difference"], radius=row["radius"],
                          spatial_total=total, spatial_phase=phase, spatial_phase_percent=100 * phase / total))
        if case["n"] == 1024 and case["width"] == 0:
            ratio_inputs[case["branch"]] = phase
    assert not expected_cases
    return dict(t=24, requested_radius=16, rows_compared=sum(c["row_count"] for c in cases),
                max_sum_error=max(c["max_sum_error"] for c in cases), cases=cases,
                fine_sharp_phase_ratio_expanded_over_compressed=ratio_inputs["expanded"] / ratio_inputs["compressed"])


def node_weights(n_inner):
    # Reduced radial functions r*u, r*v vanish at 0 and 10R. Grid stays nested.
    dr = audit.R / n_inner
    j = np.arange(1, 10 * n_inner)
    r = j * dr
    lap = sparse.diags([-1., 2., -1.], [-1, 0, 1], shape=(len(r), len(r)), format="csc") / dr**2
    shell = n_inner - 1
    amp = np.full(len(r), audit.h2)
    amp[shell] -= audit.g / dr
    lp = lap + sparse.diags(amp, format="csc")
    phase = np.full(len(r), audit.h2)
    outside = j > n_inner
    phase[outside] -= audit.eps / audit.profile(r[outside])
    rows = {}
    for label, weight in (("inner", 0.), ("mean", 0.5), ("outer", 1.)):
        # f(R)=1; only this one matrix entry changes between calculations.
        phase[shell] = audit.h2 - weight * audit.eps
        mode = audit.eigen(lp, lap + sparse.diags(phase, format="csc"))
        assert abs(mode["imag"]) < 1e-10 and mode["residual"] < 1e-7
        rows[label] = dict(s=mode["s"], eigenpair_residual=mode["residual"])
    return dict(n_inner=n_inner, dr=dr, traces=rows)


def spectrum():
    previous = read_json(HERE / "RESULTS.json")
    riccati = audit.riccati(48)
    reference = riccati["s"]
    assert abs(reference - previous["riccati"][-1]["s"]) < 1e-10
    kappa = brentq(lambda k: k * (1 + 1 / np.tanh(k * audit.R)) - audit.g, audit.h, audit.g, xtol=1e-14)
    lambda0 = audit.h2 - kappa**2
    bound = sqrt(-lambda0)
    assert 0 < reference < bound and abs(lambda0 - previous["static"]["lambda0"]) < 1e-11

    grids = [node_weights(n) for n in (64, 128, 256, 512, 1024)]
    for grid in grids:
        for trace in grid["traces"].values():
            trace["signed_error_vs_riccati"] = trace["s"] - reference
    for coarse, fine in zip(grids, grids[1:]):
        for label, trace in fine["traces"].items():
            trace["order_vs_riccati"] = log2(abs(coarse["traces"][label]["signed_error_vs_riccati"]
                                                / trace["signed_error_vs_riccati"]))
    finest = grids[-1]["traces"]
    for label, expected in (("inner", 1), ("mean", 2), ("outer", 1)):
        assert abs(finest[label]["order_vs_riccati"] - expected) < 0.2
    richardson = (4 * finest["mean"]["s"] - grids[-2]["traces"]["mean"]["s"]) / 3
    assert abs(richardson - reference) < 1e-8
    return dict(epsilon=audit.eps, omega=audit.w, R=audit.R, shell_strength=audit.g,
                fd_outer_radius=10 * audit.R, lambda0=lambda0, growth_upper_bound=bound,
                riccati=riccati, grids=grids, mean_richardson=richardson,
                mean_richardson_minus_riccati=richardson - reference)


def result(inputs, values):
    hashes = {str(p.relative_to(QHOLE)): hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}
    return json.dumps(dict(input_sha256=hashes, **values), indent=2, allow_nan=False) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=HERE)
    out = parser.parse_args().output_dir
    spectral_data = result([HERE / "reproduce.py", HERE / "RESULTS.json"], spectrum())
    phase_data = result([HERE / "PHASE_DATA.json", ARCHIVE], phase_summary())
    out.mkdir(parents=True, exist_ok=True)
    (out / "SPECTRAL_CHECK.json").write_text(spectral_data, encoding="utf-8")
    (out / "PHASE_SUMMARY.json").write_text(phase_data, encoding="utf-8")


if __name__ == "__main__":
    main()
