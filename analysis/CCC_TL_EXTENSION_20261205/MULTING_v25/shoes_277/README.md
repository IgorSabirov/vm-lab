# MULTING v25 — full SH0ES 277-observation Hubble-flow substitution

This is a separate reconstruction of the SH0ES R22 three-rung distance ladder. It does **not** add the published H0=73.04±1.04 summary as a prior: that summary was already derived from the calibrator/anchor ladder plus these Hubble-flow observations, so adding it would double count the same information.

## What is replaced

Pinned SH0ES R22 high-level data have:
- Y: 3492 observations;
- L: 47 linear parameters by 3492 observations;
- C: the full 3492×3492 covariance (Git LFS object, SHA-256 pinned).

The final 277 rows are the Hubble-flow observations. The source matrix has coefficient +1 on M_B^0 and -1 on 5log10(H0) in these rows; the 5log10(H0) column is zero in the preceding 3215 calibration equations. The implementation drops the 5log10(H0) coefficient and replaces those 277 equations by a nonlinear MULTING luminosity-distance relation. The other 3215 Cepheid, anchor, calibrator-SN and calibration equations are retained exactly. The 46 remaining linear nuisance/calibration parameters are analytically profiled at every cosmology point.

## Likelihood replacement

R22 Eq. 17 fixes a fiducial low-redshift expansion for the published linear vector (the fiducial flat-LCDM shape has q0=-0.55, j0=1). Define

\[
f_{\rm fid}(z_{HD},z_p)=\frac{1+z_p}{z_{HD}}\int_0^{z_{HD}}\frac{dz'}{\sqrt{0.30(1+z')^3+0.70}}.
\]

For each of the final 277 observations, the transformed data entering the original linear system are replaced by

\[
Y_i^{\rm eff}=Y_i+
5\log_{10}\left[
\frac{c\,z_{HD,i}\,f_{\rm fid}(z_{HD,i},z_{p,i})}
{D_{L,i}^{\rm MULTING}}
\right],
\qquad
D_{L,i}^{\rm MULTING}=(1+z_{p,i})c
\int_0^{z_{HD,i}}\frac{dz'}{H_{\rm MULTING}(z')}.
\]

The primary run uses z_p=z_HD, matching the single-redshift form printed in R22 Eq. 18. A second fit uses z_p=zHEL, the Pantheon+ convention that separates heliocentric flux redshift from the Hubble-diagram integration redshift. Both variants are published; the difference is an explicit convention sensitivity.

The full residual vector is evaluated with the **original full C_3492x3492**. No block-diagonal approximation is made: covariance between Hubble-flow SNe, calibrator SNe, Cepheid/anchor data, and calibration systematics remains intact. The 46 linear nuisance parameters including M_B^0 are profiled by generalized least squares at each nonlinear parameter point (H0,beta1,beta2). The MULTING core is imported read-only and SHA-checked.

## Row mapping and source integrity

The pinned Pantheon+SH0ES.dat table has 277 rows with USED_IN_SH0ES_HF=1, covering 0.0233<z_HD<0.15; the ordered selection is mapped positionally to matrix rows 3215–3491. The SH0ES FITS matrix does not itself contain SN names, so the positional mapping and this limitation are recorded in the source crosswalk. The 277 observations correspond to 238 distinct CID values because repeated survey light-curve entries are retained as distinct correlated observations.

The workflow pins the upstream DataRelease commit and checks the SHA-256 and size of the 48,781,440-byte Git-LFS covariance object. It publishes the 277×277 HF covariance and the 3215×277 calibration/HF cross-covariance extracted from the full matrix, plus the source crosswalk, fit result, residuals and hashes.

## Baseline recovery

Before the MULTING fit, the code fits the original 47-parameter linear likelihood directly. The reparameterized fiducial reference identity is tested against this solution: the same H0, 46 calibration parameters and chi2 must be recovered to numerical tolerance. This is an algebraic regression test, not empirical validation of MULTING.

## Scientific limits

- The luminosity-distance integral assumes spatially flat FLRW radial propagation. The MULTING donor specifies H(z), not an independent metric/curvature or photon-propagation law.
- The donor's cluster scalings, fixed Planck background inputs, and accretion prescription are unchanged.
- The 277-row SN identifier join is positional, because Y/L FITS products do not encode names; row count, HF flag, canonical file order and redshift ordering are asserted.
- The full SH0ES likelihood is used once. Do not add a separate 73.04±1.04 Gaussian H0 prior to this run.
- Comparison of full-likelihood chi2, AIC and BIC is diagnostic; it does not prove a physical force law.

Scientific acceptance remains OWNER_ONLY.
