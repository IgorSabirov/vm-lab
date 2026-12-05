# Dark-state leakage / Riemann-sheet control run

**Status:** NUMERICALLY REPRODUCED / LOCAL SHEET CHECKED / GLOBAL CAUSALITY OPEN  
**Precision:** 50 decimal digits; mpmath 1.3.0  
**Model:** three internal states, four two-body channels; not a physical QCD fit.

## Files
- control_run.py — deterministic high-precision model, Schur and determinant poles, direct/bright split, local cut and dissipativity diagnostics.
- test_control_run.py — seven regression tests.
- control_run_results.json — machine-readable inputs, certificates and pole results.
- pole_scan.csv — five complex poles, widths, direct/bright terms, scalar residues and numerical residuals.
- static_direct_bright.csv — static Schur decomposition convergence.
- reported_run_snapshot.json — historical user-reported table, deliberately separate from the corrected run.
- VALIDATION_REPORT.md — derivation, audit and limitations.
- requirements.txt — pinned numerical dependency.

The repository integrity suite also runs this package through tests/test_project_dark_state_control_run.py.

## Reproduce
From this directory:
    python -m pip install -r requirements.txt
    python control_run.py --dps 50 --output-dir numerical-evidence
    python -m unittest -v test_control_run.py

The exact energy is 1.2 - sqrt(2)/10. The mass matrix is projected to satisfy M0 d0 = Ed d0. The determinant Newton solve is initialized at the Schur root because the determinant is poorly scaled for very narrow poles. Historical values are not mixed with corrected outputs.
