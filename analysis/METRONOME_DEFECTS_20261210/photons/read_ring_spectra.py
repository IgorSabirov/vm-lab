"""Measure dip positions and prominences in the authors' Figure 4 spectra."""
import csv
from pathlib import Path

import numpy as np
from openpyxl import load_workbook
from scipy.signal import find_peaks

ROOT = Path(__file__).resolve().parent
WINDOW_NM = (1532.0, 1537.8)
SHEETS = ("fig4b_0mJcm2", "fig4b_33mJcm2", "Fig4c_sim")


def minima(sheet):
    values = np.asarray(list(sheet.values), dtype=float)
    values = values[np.argsort(values[:, 0])]
    lo, hi = WINDOW_NM
    values = values[(values[:, 0] >= lo) & (values[:, 0] <= hi)]
    wavelength, transmission = values.T
    # Some workbook grids are rounded. Enforce the physical separation in nm.
    peaks, props = find_peaks(-transmission, prominence=2.0)
    accepted = []
    for index in np.argsort(-props["prominences"]):
        wl = wavelength[peaks[index]]
        if all(abs(wl - old_wl) >= 0.9 for old_wl, _ in accepted):
            accepted.append((wl, props["prominences"][index]))
    return sorted(accepted)


if __name__ == "__main__":
    workbook = load_workbook(ROOT / "sources/floquet_dataset_2.xlsx", read_only=True, data_only=True)
    with (ROOT / "data/ring_minima.csv").open("w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(["source_sheet", "count", "wavelength_nm", "prominence_dB"])
        for name in SHEETS:
            result = minima(workbook[name])
            print(name, result)
            if result:
                writer.writerows((name, len(result), wl, depth) for wl, depth in result)
            else:
                writer.writerow((name, 0, "", ""))
    workbook.close()
