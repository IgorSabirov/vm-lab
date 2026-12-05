# MULTING v25 — independent physical and statistical audit

**Remote reproduction: PASS.** The independent audit ran on GitHub Actions on 2026-12-05. The result was PASS; the pinned source archive SHA-256 and all three author-code hashes were verified. The local audit and verifier had also passed.

Canonical remote run: [Actions run #17](https://github.com/IgorSabirov/vm-lab/actions/runs/47454472366). Artifact multing-v25-physics-audit-47454472366, ID 15903991902, 13,687 bytes, SHA-256 8daaef16eb55404caa95b18fe9ada40b8f4b290d174c23a460ab113e4c785615. It contains the actual results.json, run log and four CSV data files. The workflow reconstructed the archive from four ASCII chunks, checked SHA-256 f154a9a8a9f8f1fb3ad81dd7c2bb3174cfda77618c38f2b3a81cf7250e50a4a9, and only then extracted it. The audit took 10.402 s on the hosted runner.

## 1. Provenance and force-law dimensional audit

The source ZIP SHA-256 matches fa0e5120b6df5b60eb60b233ec11c0f7f0cd4b8a09a274bb83baf05de8dd9fa2; the author hashes for multing_core.py, generate_all_results.py and assumptions.yaml all match the source manifest. No author script or archive file was modified.

The three force expressions are dimensionally forces:
- \(F_0=-GM^2/d^2\);
- \(F_1=-2\beta_1GM(k/c^2)R/d^3\);
- \(F_2=-\beta_2G(k/c^2)^2R^2/d^4\);
- \(F_{\rm acc}=\dot m\,\Delta v\).

Here \(k/c^2\) has units of mass, \(\beta_1,\beta_2\) are dimensionless, and the acceleration \(F_{\rm total}/(M/2)/d\) has units \(s^{-2}\). Dimensional consistency is necessary, but does not establish the physical derivation, sign convention or numerical normalization. The donor itself says the “monopole/dipole/quadrupole” labels identify inverse-distance powers, not angular multipoles: the forces are angularly isotropic.

## 2. Kinematic bridge

With \(H=\dot s/s\) and \(\dot z=-(1+z)H\):

\[
\frac{\ddot s}{s}=\dot H+H^2,\qquad
\frac{dH^2}{dz}=\frac{2}{1+z}\left(H^2-\frac{\ddot s}{s}\right).
\]

The author code comments that its force-derived addot_over_a is \(-\dot H\), not \(\ddot s/s\), and integrates \(dH^2/dz=2A_{\rm code}/(1+z)\). The independent audit computed both branches without patching the donor.

On the same hybrid source-precision data and suggested partial covariance:
- code/archive \(-\dot H\) branch: \(\chi^2=15.932956\);
- literal acceleration branch identifying \(A_{\rm force}=\ddot s/s\): \(\chi^2=25.971378\);
- literal branch with diagonal errors: \(\chi^2=47.007685\).

In the literal suggested-covariance fit, \(\beta_1/10^{10}=0.01257\) and \(\beta_2/10^{17}\simeq1.95\times10^{-28}\): the optimizer nearly eliminates the quadrupole term. This is a large change in fitted interpretation, not proof that the smaller-\(\chi^2\) branch is physically true. The missing step is a derivation connecting the relative Newtonian acceleration of \(s\) to \(-\dot H\), or an explicit statement that they are distinct dynamical variables.

## 3. Accretion feedback

Only \(H\) inside \(\dot m=1.1HM\) was changed from fixed Planck \(H_{\Lambda{\rm CDM}}\) to the fitted \(H_{\rm model}\); all other Planck-dependent scalings (\(E(z)\), \(\rho_{\rm crit}\), \(R_{500}\)) were retained.

| Quantity | Fixed Planck H | H_model in m_dot | Relative change |
|---|---:|---:|---:|
| \(H_{0,\rm anchor}\) | 73.219788 | 73.219113 | −0.00092% |
| \(\beta_1/10^{10}\) | 1.394555 | 1.394356 | −0.01427% |
| \(\beta_2/10^{17}\) | 7.568695 | 7.564545 | −0.05484% |
| \(\chi^2\) | 15.932956 | 15.950699 | +0.017742 |

Conservative and extra-conservative covariance variants give beta shifts up to approximately 0.18%; the all-diagonal variant changes both beta values by approximately +0.24%. This is a one-substitution sensitivity test. It is not a fully self-consistent cosmology: the gas, radius and critical-density scalings still use fixed Planck E(z), and f_merge=0.25, f_coh=1/3 and the sign of F_acc remain modelling choices, not a first-principles merger-flow derivation.

### Temperature-normalization sensitivity

The author code uses T0=3.7163 keV. Its YAML explicitly notes this was recalibrated down from 6 keV to obtain an approximately 0.13 gas fraction, while giving a temperature below weak-lensing-calibrated M-T values around 7 keV for the same mass; the source marks this tension unresolved.

The independent fixed-geometry sensitivity calculation T0 → 7 keV gives:
- T/T_baseline = 1.8836;
- M_gas/M_gas,baseline = 4.1302;
- k/k_baseline = 7.7796;
- F1/F1,baseline = 7.7796;
- F2/F2,baseline = 60.5226;
- gas fraction would be approximately 0.537 if the same total mass were retained.

This is not a refit or a claim that 7 keV is the correct value. It quantifies how strongly the force hierarchy depends on an explicitly unresolved thermodynamic normalization.

## 4. Likelihood and covariance

The audit preserves all 31 cosmic-chronometer rows with source crosswalks. It reconstructed a suggested 15x15 Moresco block from the published source terms (statistical diagonal + IMF outer product + SPS odd-one-out outer product). The suggested block reproduces the public notebook's determinant target:
- determinant 4.5597911e33;
- minimum eigenvalue 17.247664;
- condition number 143.82;
- maximum absolute pairwise correlation 0.466.

Conservative and extra-conservative variants were also generated and remain positive definite. The audit's 33x33 matrix is **partial/hybrid**, not a complete 33-point covariance: only 15 Moresco points have this source-specific block; the other 16 CC points and SH0ES/DESI pseudo-points remain diagonal. Unknown cross-source blocks are not invented. One selected point at z=1.965 is outside the source systematic grid 0.075 <= z <= 1.475; the published notebook's endpoint-clamping interpolation convention is preserved and disclosed.

The hybrid suggested-covariance fit gives:
- chi-squared = 15.932956, nominal dof 30;
- contributions: Moresco 15-point block 5.97788, other 16 CC diagonal 9.82326, SH0ES pseudo-point 0.02989, DESI pseudo-point 0.10193.

The local Hessian approximation reports an almost exact beta1-beta2 correlation: +0.999911 for the suggested hybrid fit (and similarly >0.9997 in other variants). The Jacobian condition number is about 480. Thus the two force couplings are poorly separated by this dataset/model combination. The nominal local linearized uncertainties are not a full posterior and do not address nonlinear boundaries, prior sensitivity or multimodality. A joint posterior/profile-likelihood exploration is required before interpreting beta1 and beta2 independently.

Two data-handling issues also remain:
- SH0ES H0=73.04±1.04 is a Cepheid-SN distance-ladder constraint over a redshift interval (the source file notes 0.0233–0.15); the donor represents it as one H(z=0.0233) pseudo-point.
- DESI Ly-alpha BAO measures correlated (D_M/r_d,D_H/r_d), with rho=-0.431. The donor converts D_H/r_d=8.632±0.101 to H=236.1±2.8 km/s/Mpc using fixed r_d=147.09 Mpc and discards the correlated D_M/r_d datum. This is not an r_d-independent direct H measurement.

## 5. Result 11 — remains unresolved

No exact v12(r0) is claimed. The archived dialogue's 327 km/s is explicitly labelled pairwise velocity dispersion, not signed mean radial pairwise infall v12; an RMS dispersion cannot be substituted for sdot in H0,anchor=sdot/s.

Cen et al. distinguish mean pairwise v12 (Fig. 3) from one-dimensional pairwise dispersion sigma12(1D) (Fig. 4), and do not tabulate v12 at r approximately 20.7 h^-1 Mpc. The relevant figure point has not been independently digitized. Additionally, Basilakos & Plionis report a correlation length r0=20.7(+4.0,-3.8) h^-1 Mpc (quoted uncertainties are 2 sigma), not the mean intercluster separation 49.15 h^-1 Mpc. Their richness selection S1 is approximately Abell R>=0, unlike the Cen rich-cluster sample R>=1.

The arithmetic 327/30.9 approximately 10.6 km/s/Mpc is therefore **not a physical reconstruction**; it divides the wrong statistic by a different statistical length. In machine-readable output mean_v12_at_r0 remains null, as required.

## Reproducibility and scientific boundary

The independent audit package and its code/data are stored in the branch; Actions run #17 repeated the audit remotely and passed the SHA, source, matrix and numerical assertions. The run artifact contains actual results.json, log and four CSVs. This audit checks source integrity, dimensional consistency, the kinematic identity, one controlled accretion substitution and partial covariance handling. It does **not** validate the empirical force law, establish the correct kinematic branch, reconstruct a complete likelihood, determine exact Result 11, or promote scientific acceptance. The author archive remains unchanged; U006/L09 and OWNER_ONLY status remain unchanged.
