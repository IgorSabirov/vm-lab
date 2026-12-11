"""Recompute the reported two-channel and quantum summaries from the checked-in data."""
import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def rows(name):
    with (ROOT / name).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def near(actual, expected, tolerance):
    if not math.isclose(float(actual), float(expected), abs_tol=tolerance, rel_tol=0.0):
        raise ValueError(f"{actual} differs from {expected} by more than {tolerance}")


def check_spectrum(radius, expected_minimum, expected_depth):
    data = rows(f"fano/data/spectrum_{radius}.csv")
    frequencies = [float(row["Hz"]) for row in data]
    if len(data) != 8851 or not all(a < b for a, b in zip(frequencies, frequencies[1:])):
        raise ValueError(f"Incomplete or unordered spectrum at {radius} mm")
    for row in data:
        for component in ("re", "im"):
            for overall, t_path, r_path in (("theta", "T", "R"), ("pivot", "pT", "pR")):
                combined = float(row[f"{t_path}_{component}"]) + float(row[f"{r_path}_{component}"])
                near(combined, row[f"{overall}_{component}"], 1e-14)
    row, = [r for r in rows("fano/data/minima.csv") if int(r["radius"]) == radius and int(r["panels"]) == 768]
    db = 20 * math.log10(float(row["total"]) / math.hypot(float(row["T"]), float(row["R"])))
    near(db, row["dB"], 1e-9)
    near(db, expected_depth, .06)
    near(row["drive_Hz"], expected_minimum, .00001)


def check_clocks():
    data = rows("frequency/data/autonomous.csv")
    frequencies = {(int(r["radius_mm"]), int(r["mask"])): float(r["f1_Hz"]) for r in data}
    for r in data:
        near(r["f1_Hz"], r["f2_Hz"], 1e-7)
        near(r["f1_Hz"], r["f3_Hz"], 1e-7)
    for r in rows("frequency/data/readouts.csv"):
        radius = int(r["radius_mm"])
        f = {m: frequencies[radius, m] for m in (0, 3, 4, 7)}
        near(f[0], r["f0_Hz"], 1e-7)
        near(f[0] - f[3] - f[4] + f[7], r["frequency_interaction_Hz"], 1e-8)
        near(f[0], {70: 1.77790, 85: 1.77513}[radius], 5e-6)


def check_packets():
    selection = {(int(r["radius_mm"]), int(r["sign"])): r
                 for r in rows("selectivity/data/selection.csv") if int(r["panels"]) == 768}
    for file in ("nonlinear.csv", "nonlinear_refined.csv"):
        for r in rows(f"selectivity/data/{file}"):
            if int(r["RK4_steps_per_cycle"]) == 19200 and int(r["wait_cycles"]) == 700:
                linear = float(selection[int(r["radius"]), int(r["side"])]["cos_advance_us_per_uNm"])
                near(float(r["time_advance_us_per_uNm"]) / linear, 1, .002)
    near(selection[70, -1]["during_nrad_per_uNm"], 1.61, .01)
    near(selection[70, 1]["during_nrad_per_uNm"], 21.08, .01)
    control = [r for r in rows("selectivity/data/single_channel_refined.csv") if int(r["wait_cycles"]) == 600]
    if len(control) != 4:
        raise ValueError("Missing single-channel phase/amplitude controls")
    for r in control:
        expected = 18.72 if float(r["start_fraction"]) == .5 else -18.72
        near(r["time_advance_us_per_uNm"], expected, .01)


def check_quantum():
    pair = {int(r["theta_deg"]): r for r in rows("quantum_seed/pair.csv")
            if r["marker"] == "internal_marker" and float(r["t"]) == 1.25}
    near(pair[0]["chi_BA"], .016230, 1e-6)
    near(pair[-30]["chi_BA"], -.013272, 1e-6)
    ppt, = rows("quantum_ring/ppt_margin.csv")
    near(float(ppt["grid_min"]) - float(ppt["loss"]), .02401027, 1e-8)
    block, = [r for r in rows("quantum_ring/bounds.csv") if int(r["r"]) == 2]
    near(2 * math.hypot(1, float(block["min_abs"])), 2.063697, 1e-6)
    assisted, = rows("quantum_ring/assistance_summary.csv")
    near(2 * math.hypot(1, float(assisted["lower"])), 2.476968, 1e-6)
    comparisons = rows("audit/reference/rerun_comparison.csv")
    if len(comparisons) != 15 or any(r["identical_bytes"] != "True" for r in comparisons):
        raise ValueError("Quantum table replay disagrees with the source archives")


if __name__ == "__main__":
    check_spectrum(70, 8.85550, -33.3)
    check_spectrum(85, 8.84318, -25.3)
    direct = rows("fano/data/direct_check.csv")
    if len(direct) != 4 or max(float(r["relative_complex_error_total"]) for r in direct) >= .01:
        raise ValueError("Direct sinusoidal checks exceed one percent")
    check_clocks()
    check_packets()
    check_quantum()
    print("OK: 2 complex spectra, 4 sine checks, coupled clocks, finite packets and quantum controls")
