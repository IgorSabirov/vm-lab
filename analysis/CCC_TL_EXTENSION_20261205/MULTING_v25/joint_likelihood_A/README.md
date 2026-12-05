# MULTING v25 — Option A joint likelihood

## Chosen data contract

Option A uses **34 residual components**, not 33:

1. the original 31 MULTING cosmic-chronometer measurements;
2. one Gaussian SH0ES prior on H_model(0) = 73.04 ± 1.04 km s^-1 Mpc^-1;
3. the two correlated DESI DR2 Ly-alpha BAO observables [D_M/r_d, D_H/r_d] at z_eff=2.33.

The 31x31 CC matrix is built from the Moresco 15x15 covariance block and the exact source-precision diagonal errors of the other 16 heterogeneous CC measurements. Unknown off-diagonal terms are listed in CORRELATION_REGISTER.csv; their zero values are operational assumptions, not measured independence. The Moresco 15-row covariance is not extrapolated as if it were measured for all other CC sources.

DESI retains the published two-dimensional covariance with rho(D_M/r_d,D_H/r_d)=-0.431. The sound horizon r_d is fitted as a free positive nuisance parameter; no Planck prior is imposed.

The distance conversion D_M=c integral dz/H(z) is a **flat-geometry closure assumption**. The donor MULTING core supplies H(z) but no independent curvature/distance prescription.

## Likelihood

chi2_A = DeltaH_CC^T C_CC^-1 DeltaH_CC
       + ((H_model(0)-73.04)/1.04)^2
       + DeltaBAO^T C_BAO^-1 DeltaBAO.

The SH0ES prior is applied at z=0, not at the archival pseudo-point z=0.0233.

## B diagnostic

B is re-fitted on the same CC31 covariance but restores the archival rule: SH0ES as H(z=0.0233), DESI reduced to a single H(z=2.33) point derived from D_H/r_d with fixed Planck r_d=147.09 Mpc. B drops D_M/r_d and the BAO cross-covariance. The A-vs-B parameter shifts are the headline sensitivity comparison. Total chi-square differences are not a formal likelihood-ratio test because the observable vectors differ.

## SH0ES high-level covariance

The official R22 DataRelease repository contains Y/L/C high-level products, including a 3492x3492 C matrix in Git LFS. The workflow pins its upstream commit, verifies the LFS object SHA and analytically marginalizes the 47-parameter linear likelihood. The released full matrix / final q parameter appears associated with the high-z-SN-included H0=73.30±1.04 variant, distinct from the main Cepheid-SN 73.04±1.04 result. Therefore A retains the explicitly chosen 73.04±1.04 Gaussian summary; the public matrix is audited separately and is not falsely labelled as covariance of the 73.04 variant. The Hubble-flow SN rows have not been re-fit using MULTING luminosity distances.

## Reproduction

The workflow reconstructs the source precision tables from the parent audit bundle, builds the 31x31 and 34x34 matrices, imports the byte-pinned donor multing_core.py, fits A and B controls, audits the official SH0ES Y/L/C product, and publishes matrices/results as a new commit on this research branch.

Scientific status remains OWNER_ONLY.
