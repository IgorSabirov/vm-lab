# Scalar vacuum sector: coupled Q/S/G states, hadronic continua, Fano-like interference

**Status:** RESEARCH / TOY MODEL REPRODUCED / PHYSICAL FIT NOT PERFORMED  
**Date:** 2026-12-05  
**Source context:** ToV SRC-VACUUM-2 (ToV PR #119; donor source in vm-lab PR #237).

This package records the two-level open-system calculation and defines, without fitting invented parameters, the next multichannel scalar-isoscalar model.

## Contents

- REPORT.md: derivation, interpretation, scope and physical extension.
- SCALAR_VACUUM_MULTICHANNEL_ANALYSIS.md: three-state coupled-channel equations, numerical method, sheet search and limitations.
- TARGET_TASK_MAPPING.md: mapping from computed outputs to target tasks and open physical questions.
- dark_state_riemann_sheet/: exact-Ed 50-dps control run for BIC leakage, pole scan, direct/bright decomposition, cut diagnostics and historical-data audit.
- toy_two_level.py and test_toy_two_level.py: executable two-level toy model and regression tests.
- toy_profile.csv and toy_results.json: generated two-level profile and result record.
- pdg2025_targets.json: PDG 2025 reference targets, separate from toy outputs.
- physical_model_template.json: uncalibrated N/S/G plus hadronic-channel schema.

## Scientific boundary

The two-level calculation is a mathematical toy model, not a fit to f0(1500), f0(1710), or a physical QCD resonance. The N/S/G coupled-channel model and dark-state leakage calculation are also model-level numerical results. They do not establish a QCD BIC, a glueball assignment, global causality, full S-matrix unitarity, or a completed Fano residue analysis.
