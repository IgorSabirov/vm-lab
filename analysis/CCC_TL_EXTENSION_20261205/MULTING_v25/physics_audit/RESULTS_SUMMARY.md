# MULTING v25 — independent audit results

**Local reproduction: PASS.** The independent audit was rerun on 2026-12-05 in 15.806 s. The source ZIP SHA-256 and all three pinned author-code hashes passed. The structural and numerical verifier passed.

## 1. Kinematic bridge

For H = s_dot/s and z_dot = -(1+z)H:

\[
\ddot{s}/s=\dot H+H^2,\quad
d(H^2)/dz=2(H^2-\ddot{s}/s)/(1+z).
\]

The author code comments that its force-derived addot_over_a is -Hdot, not sddot/s, and integrates d(H²)/dz = 2 A_code/(1+z). Both interpretations were run without altering the author source. On hybrid source-precision data and the same suggested partial covariance: archived ODE chi²=15.932956; literal acceleration bridge chi²=25.971378. With diagonal errors, literal bridge chi²=47.007685. This is a specification ambiguity, not proof that either branch is physically correct.

## 2. Accretion feedback

Only H in mdot=1.1 H M was switched from fixed Planck H_LCDM to fitted H_model; other Planck scalings were held fixed.

| Quantity | Fixed Planck | H_model in mdot | Change |
|---|---:|---:|---:|
| H0 anchor (km/s/Mpc) | 73.219788 | 73.219113 | -0.00092% |
| beta1 / 1e10 | 1.394555 | 1.394356 | -0.01427% |
| beta2 / 1e17 | 7.568695 | 7.564545 | -0.05484% |
| chi² | 15.932956 | 15.950699 | +0.017742 |

This is a one-substitution sensitivity, not a fully self-consistent cosmology or first-principles accretion derivation. f_merge, f_coh, force sign, E(z), rho_crit and R500 retain model/Planck assumptions.

## 3. Likelihood and covariance

- 31 CC rows have a source-precision crosswalk. Fifteen Moresco-labelled points receive a suggested 15x15 covariance reconstructed from public IMF and SPS terms.
- det(C15)=4.5597910663e33; minimum eigenvalue=17.247664. The 15x15 block is symmetric positive-definite.
- The 33x33 hybrid partial covariance embeds this block and leaves other CC/pseudo-point entries diagonal. Unknown cross-source covariance is not invented.
- SH0ES H0=73.04±1.04 is a distance-ladder inference over a redshift interval; the donor encodes it as one pseudo-point at z=0.0233.
- DESI Ly-alpha measures correlated DM/rd and DH/rd with rho=-0.431. The donor converts DH/rd to H using a fixed Planck-like rd=147.09 Mpc and discards DM/rd and covariance. It is not rd-independent direct H.

## 4. Result 11

Exact v12(r0) remains unresolved. The historical 327 km/s value in the archive dialogue is labelled pairwise velocity dispersion, not signed mean radial pairwise infall v12. It cannot be used as s_dot in H0_anchor=s_dot/s. Cen et al. define v12 and sigma12 separately and provide no tabulated v12 at r≈20.7 h^-1 Mpc; the figure has not been independently digitized.

Basilakos & Plionis' correlation length r0=20.7(+4.0,-3.8) h^-1 Mpc is not their mean intercluster separation 49.15 h^-1 Mpc; cluster-richness selections also differ (Cen rich R>=1, B&P S1 approximately R>=0). Therefore no new exact value is published; mean_v12_at_r0 remains null.

## Reproducibility and boundary

The bundle contains the complete machine-readable results, source-precision inputs, 15x15 and 33x33 covariance CSVs, systematics data, references, code and verification checks. The author archive remains unchanged. This audit checks code-derived equations and data handling; it is not empirical validation of the force law, a complete 33-point likelihood or scientific acceptance.
