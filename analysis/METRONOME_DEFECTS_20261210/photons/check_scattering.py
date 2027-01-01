"""Run 25 points of the authors' original sphere-array scan."""
import ast
import csv
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "sources/ustimenko/spheres.py"


def load_calculation():
    # Keep imports, material, 401-point grids and compute_svd exactly as published.
    # The next top-level statement dispatches 401 x 401 jobs and opens figures.
    prefix = []
    for node in ast.parse(SOURCE.read_text()).body:
        if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name):
            if node.targets[0].id == "results":
                break
        prefix.append(node)
    namespace = {}
    exec(compile(ast.Module(body=prefix, type_ignores=[]), str(SOURCE), "exec"), namespace)
    return namespace


if __name__ == "__main__":
    model = load_calculation()
    with (ROOT / "data/scattering_check.csv").open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["lambda_nm", "theta_deg", "reflectance", "inverse_max_sv_T", "inverse_max_sv_S"])
        for j in (35, 40, 43, 44, 50):
            for i in (180, 198, 200, 202, 220):
                _, _, *result = model["compute_svd"](i, j)
                values = np.asarray(result, dtype=float)
                assert np.isfinite(values).all() and -1e-8 <= values[0] <= 1.0 + 1e-8
                writer.writerow([model["wavelengths"][j], model["theta"][i], *values])
    print("Checked 25 points using the original function.")
