# Three-state N/S/G coupled-channel numerical analysis

**Status:** executable toy analysis; not a physical QCD fit.  
**Units:** GeV throughout the coupled-channel script.

## Reproduction

From the repository root:

\`\`\`bash
python -m pip install -r requirements-ci.txt
python analysis/SCALAR_VACUUM_FANO_20261205/scalar_vacuum_multichannel.py \
  --output-dir numerical-evidence/scalar-vacuum
python -m unittest -v \
  tests/test_project_scalar_vacuum_multichannel.py \
  tests/test_project_scalar_vacuum_multichannel_cli.py
\`\`\`

The script writes:

- \`scalar_vacuum_multichannel_results.json\`: inputs, matrix diagnostics, thresholds, normalization, width-scaling fit, and accepted pole candidates;
- \`scalar_vacuum_multichannel_poles.csv\`: complex determinant-zero candidates and residuals, labelled by sheet;
- \`scalar_vacuum_dark_width_scan.csv\`: imposed-deformation scan.

The CI suite runs the two test modules through the existing \`test_project*.py\` integrity-test discovery. The CLI test executes the full pole-search path and verifies that all three evidence files are produced.

## Coupling algebra

The internal basis is \((N,S,G)\), with four illustrative two-body channels
\((\pi\pi,K\bar K,\eta\eta,\eta\eta')\). For the chosen coupling rows,

\[
g_N-\frac{g_S}{\sqrt2}-g_G=0
\]

holds componentwise for every \(\phi\). Thus

\[
W^T d_0=0,\qquad
d_0=\frac{1}{\sqrt{10}}(2,-\sqrt2,-2)^T,
\]

and \(\operatorname{rank}W\leq2\). The test suite checks the identity numerically at a sample of \(\phi\), the rank, and the null residual.

This is an algebraic property of the supplied coupling ansatz. It is not an independently measured relation among QCD decay amplitudes.

## Mass alignment and BIC conditions

The aligned illustrative mass matrix is chosen so that

\[
M_0d_0=E_d d_0.
\]

Together with \(W^Td_0=0\), the factorized self-energy
\[
\Sigma(z)=W\,\mathrm{diag}(\Sigma_c(z))\,W^T
\]
satisfies \(\Sigma(z)d_0=0\). The script checks that \(E_d\) lies above at least one listed two-body threshold. In this finite model, these conditions produce an exactly decoupled embedded eigenstate.

The generic comparison mass matrix is not aligned to \(d_0\). A null vector of \(W^T\) alone is not enough: the mass operator must preserve that direction. The numerical diagnostics therefore report both the coupling-null residual and the mass-eigenvector residual.

The BIC statement is conditional on this factorized model and its chosen parameters. It is not evidence for a QCD BIC.

## Energy-dependent loops and sheets

For channel masses \(m_a,m_b\),

\[
q_c(z)=\frac{
\sqrt{z^2-(m_a+m_b)^2}\,
\sqrt{z^2-(m_a-m_b)^2}
}{2z},
\]

and the regulated loop is

\[
\Sigma_c(z)=-i\kappa^2\frac{q_c(z)}{z}
\exp\!\left[-\frac{q_c(z)^2}{4\beta^2}\right].
\]

The principal square roots define the reference sheet. A sheet is represented explicitly by four signs, one per channel; changing a sign flips that channel's momentum across its cut. The code searches all \(2^4=16\) sign combinations.

The \(\eta\eta'\) threshold is
\[
m_\eta+m_{\eta'}=1.50564\ \mathrm{GeV},
\]
not \(2m_{\eta'}\). This corrects the inconsistent threshold convention in the earlier draft code.

On the upper rim of an open-channel cut, the construction gives
\(\Gamma(E)=-2\,\mathrm{Im}\Sigma(E+i0)\), with a positive-semidefinite
absorptive matrix. The code normalizes \(\kappa^2\) so that
\[
\operatorname{tr}\Gamma(1.70\ \mathrm{GeV})=0.65\ \mathrm{GeV}.
\]
This is an imposed normalization input. It is not a prediction or a fitted physical coupling.

## Pole search

The script solves
\[
\det[zI-M_0-\Sigma(z)]=0
\]
by applying \`scipy.optimize.root\` to the real and imaginary parts of the determinant. It uses a finite grid of complex starting points for every labelled sheet, rejects unsuccessful or non-finite solutions, requires a small determinant residual, and deduplicates roots within each sheet.

This is a candidate search, not a completeness proof. A serious physical pole analysis would additionally require:
- analytically controlled sheet conventions and continuation paths;
- stability under seed-grid expansion and solver changes;
- explicit tracking of roots as parameters vary;
- treatment of branch points and nearby thresholds;
- a dispersive self-energy with justified subtraction constants;
- fit to complex scattering/production data with covariance information.

The JSON records the solver residual and sheet for every retained candidate. An empty candidate list is a valid numerical outcome; it must not be silently replaced by guessed poles.

## Dark-width perturbation

The code imposes the deformation
\[
W_{G,c}\mapsto W_{G,c}
\left(1-\varepsilon,\ 1,\ 1-\frac{\varepsilon}{3},\ 1\right).
\]
It then computes
\[
\Gamma_d^{(1)}(E)=d_0^T\Gamma(E)d_0
\]
and fits the log-log slope against \(\varepsilon\).

For this chosen deformation, \(W_\varepsilon^Td_0=O(\varepsilon)\), so the projected width is expected to scale as \(O(\varepsilon^2)\). The script tests that numerical exponent. This is a first-order projected-width diagnostic, **not** a full complex pole-width calculation, and the deformation is not derived from a chiral Lagrangian or QCD.

A fourth channel preserves the dark direction only if its coupling vector is orthogonal to \(d_0\). A generic fourth vector can raise the coupling rank to three and remove the common null direction; the regression tests check both cases.

## Scope exclusions

This package does not:
- fit \(f_0(1370)\), \(f_0(1500)\), \(f_0(1710)\), or any other resonance;
- identify a bare diagonal mass with a Breit-Wigner mass or a pole position;
- include the four-pion continuum or its substructure;
- supply measured channel couplings, relative phases, or background amplitudes;
- extract a physical Fano parameter \(q\);
- establish a physical glueball fraction or QCD BIC.

The numerical output is a reproducible examination of a specified finite-dimensional ansatz. Promotion to phenomenology requires externally sourced amplitudes, uncertainties, a complete channel model, and a declared fit protocol.
