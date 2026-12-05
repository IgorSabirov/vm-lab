# Scalar vacuum sector: coupled Q/S/G states, hadronic continua, Fano-like interference

**Status:** RESEARCH / TOY MODEL REPRODUCED / PHYSICAL FIT NOT PERFORMED  
**Date:** 2026-12-05  
**Source context:** ToV `SRC-VACUUM-2` (ToV PR #119; donor source in vm-lab PR #237).

This package records the two-level open-system calculation and defines, without fitting invented parameters, the next multichannel scalar-isoscalar model.

## Contents

- `REPORT.md`: derivation, interpretation, scope and physical extension.
- `SCALAR_VACUUM_MULTICHANNEL_ANALYSIS.md`: three-state coupled-channel equations, numerical method, sheet search and limitations.
- `TARGET_TASK_MAPPING.md`: explicit mapping from computed outputs to the original research targets; separates closed toy-model tasks from open physical-QCD tasks and the unimplemented #223 mirror bridge.
- `toy_two_level.py`: executable NumPy implementation of the exact two-level model.
- `test_toy_two_level.py`: regression tests for poles, widths, the amplitude zero and the small-mixing law.
- `toy_profile.csv`: generated profile samples on a fixed energy grid.
- `toy_results.json`: poles, widths, zero, selected profile values and small-mixing coefficients.
- `pdg2025_targets.json`: PDG 2025 reference targets for f0(1500) and f0(1710), kept separate from toy-model outputs.
- `physical_model_template.json`: uncalibrated N/S/G plus hadronic-channel model schema.

## Reproduce

Requires Python 3.10+ and NumPy.

```bash
python toy_two_level.py --write-data
python -m unittest -v test_toy_two_level.py
```

The script writes the CSV and JSON beside itself. No external data download is required.

## Critical status boundary

The two-level calculation is a mathematical toy model. It does **not** fit f0(1500), f0(1710), or any physical QCD resonance. In particular:

- (m_1=1), (m_2=1.2), (delta=0.15), and (Gamma_b=1) are dimensionless illustrative parameters.
- The model has one open continuum channel, not the physical set of hadronic channels.
- Its exact amplitude zero is a zero of the toy amplitude.
- The calculated line shape has broad/narrow pole interference and is Fano-like. A unique real textbook Fano parameter (q) has **not** been established.
- The earlier conversational estimate (q\\simeq0.5171) is withdrawn: it depended on an unspecified local background convention and is not a reproducible model invariant.
- The N/S/G multichannel model is a template only. Its couplings, self-energies and background amplitudes are unset.

No physical claim, BIC claim for QCD, or algebra-to-observable derivation is promoted by this package.
