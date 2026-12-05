# Research report: scalar vacuum sector and multichannel resonance bridge

## 1. Scope and epistemic labels

This report separates:

- **[COMPUTED]** exact and numerical results from the supplied two-level matrix model;
- **[STANDARD FORMALISM]** open-channel effective Hamiltonian and multichannel scattering equations;
- **[MODEL PROPOSAL]** the N/S/G scalar-isoscalar extension;
- **[NOT ESTABLISHED]** physical QCD calibration, a QCD BIC, and the map from vacuum algebra to phenomenological parameters.

The purpose is to create a falsifiable computational interface, not to claim that the physical bridge has already been completed.

## 2. Reproduced two-level model

The internal basis is ((|B\rangle,|D\rangle)), with one common continuum channel:

[
W=\begin{pmatrix}1\\0\end{pmatrix},\qquad
\Gamma=WW^\dagger=\begin{pmatrix}1&0\\0&0\end{pmatrix}.
]

The Hermitian internal matrix and effective Hamiltonian are

[
M=\begin{pmatrix}m_1&\delta\\\delta&m_2\end{pmatrix},\qquad
H_{\rm eff}=M-\frac{i}{2}WW^\dagger.
]

The scattering convention used by the code is

[
S(E)=1-iW^\dagger(E-H_{\rm eff})^{-1}W,
\qquad
f(E)=\frac{S(E)-1}{2i}.
]

For real (E), real parameters and this one-channel normalization,

[
f(E)=-\frac{E-m_2}
{2\left[(E-m_1+i/2)(E-m_2)-\delta^2\right]},
\qquad
\sigma(E)=|f(E)|^2.
]

For (m_1=1), (m_2=1.2), (delta=0.15):

[
H_{\rm eff}=\begin{pmatrix}1-i/2&0.15\\0.15&1.2\end{pmatrix}.
]

**[COMPUTED]** Eigenvalue poles (sorted by increasing real part):

[
z_1=0.9810262236-0.4601303393i,
\quad
z_2=1.2189737764-0.0398696607i.
]

The pole widths (-2\operatorname{Im}z_j) are

[
\Gamma_1=0.920260679,qquad
\Gamma_2=0.079739321.
]

Their sum is 1, equal to the trace width of the single bright bare state.

The numerator gives an exact real-axis zero:

[
E_0=m_2=1.2,\qquad f(E_0)=0.
]

This is a zero of the toy elastic amplitude. It is not a pole and it is not, by itself, a BIC.

## 3. What is and is not meant by “Fano” here

The amplitude is a rational function with two complex poles and one real zero. The line shape is asymmetric because the broad and narrow pole contributions interfere. It is therefore appropriate to call this a **Fano-like two-pole interference profile**.

It is not justified to quote a unique real textbook parameter (q) without specifying a background/resonance decomposition and a local approximation. The exact amplitude has a complex, energy-dependent remainder when one pole is designated as “background”. Consequently the conversational estimate (q\simeq0.5171) is withdrawn and is not stored as a result.

A canonical single-resonance Fano representation

[
\sigma\propto\frac{(\epsilon+q)^2}{1+\epsilon^2}
]

requires a specified coherent background amplitude and the conventions for its phase and normalization. This package does not assert that those assumptions hold for the toy amplitude.

## 4. Small-mixing width

At (delta=0), the dark basis vector (d=(0,1)^T) is an eigenvector of (M) and satisfies (W^\dagger d=0). It is an exact BIC in this one-continuum toy model.

For small nonzero (delta), the narrow pole acquires a width

[
\Gamma_{\rm narrow}(\delta)=
\frac{\Gamma_b}
{(m_2-m_1)^2+(\Gamma_b/2)^2}\,\delta^2+O(\delta^4),
]

where (\Gamma_b=1) in the supplied code. With (m_2-m_1=0.2),

[
C=\frac{1}{0.2^2+0.5^2}=3.448275862.
]

This coefficient agrees with the numerical small-(delta) limit. It is a perturbative result for this model and normalization, not a universal “Fano law”.

The BIC condition is

[
W^\dagger d=0,\qquad Md=E_Bd,
]

with (E_B) embedded in the continuum. For (delta\ne0), the dark subspace is not invariant under (M), so the exact BIC is lost.

## 5. Physical scalar-isoscalar extension

The intended quantum numbers are

[
I=0,\qquad J^{PC}=0^{++}.
]

A two-state (Q/G) truncation is useful for mechanism studies, but a minimally more realistic flavour basis is

[
|N\rangle=(|u\bar u\rangle+|d\bar d\rangle)/\sqrt2,
\qquad |S\rangle=|s\bar s\rangle,
\qquad |G\rangle=|gg\rangle.
]

Here (G) means a glueball-like basis component, not an experimentally established pure two-gluon asymptotic state.

The internal matrix is

[
M_0=\begin{pmatrix}
m_N&\delta_{NS}&\delta_{NG}\\
\delta_{NS}&m_S&\delta_{SG}\\
\delta_{NG}&\delta_{SG}&m_G
\end{pmatrix}.
]

The open hadronic channels to be considered include

[
\pi\pi,\quad K\bar K,\quad \eta\eta,\quad
\eta\eta',\quad 4\pi,\ldots
]

The 4-pion sector is not a simple stable two-body channel: it has multi-body phase space and resonant substructure. It must not be represented by an arbitrary constant width without a controlled approximation.

Let (W_{ic}(E)) couple internal state (i\in\{N,S,G\}) to physical channel (c). A general self-energy is

[
\Sigma_{ij}(z)=\sum_c\int_{E_c^{\rm th}}^\infty
\frac{g_{ic}(E')g^*_{jc}(E')}{z-E'}\,d\mu_c(E').
]

Then

[
H_{\rm eff}(z)=M_0+\Sigma(z),\qquad
\Sigma(E+i0)=\Delta(E)-\frac{i}{2}\Gamma(E).
]

The dispersive shift and absorptive width are linked by analyticity; they must not be independently tuned without justification. In a simplified normalization, (\Gamma(E)=W(E)W^\dagger(E)), but phase-space factors and channel normalizations must be explicit.

The poles satisfy

[
\det[zI-M_0-\Sigma(z)]=0
]

on the appropriate Riemann sheet. Breit-Wigner masses and widths are not interchangeable with complex T-matrix pole positions.

## 6. Multichannel scattering and interference

For channel labels (a,b), a resonant amplitude has the schematic form

[
T_{ba}(E)=T^{\rm bg}_{ba}(E)+
W_b^\dagger(E)[E I-H_{\rm eff}(E)]^{-1}W_a(E).
]

The observable intensity contains

[
|T_{ba}|^2=|T^{\rm bg}_{ba}|^2+|T^{\rm res}_{ba}|^2+
2\operatorname{Re}[(T^{\rm bg}_{ba})^*T^{\rm res}_{ba}].
]

A Fano profile requires coherent contributions to the same observed amplitude. A dip in one channel does not imply a zero in all channels. The background must be constrained by data or a separately justified model.

For a multichannel BIC, a nonzero internal vector (d) must satisfy

[
W^\dagger(E_B)d=0,
\qquad
[M_0+\Delta(E_B)]d=E_Bd,
]

and (E_B) must lie in an open continuum. If (W) has full row rank (rank 3 for the N/S/G basis), no nonzero dark internal vector exists. Rank deficiency is necessary but not sufficient: the nullspace must also be invariant under the Hermitian internal dynamics.

## 7. PDG 2025 phenomenological targets (not fitted)

The attached `pdg2025_targets.json` records:

- (f_0(1500)): T-matrix pole estimate \((1430\text{–}1530)-i(40\text{–}90)\) MeV; Breit-Wigner mass (1522\pm25) MeV; full Breit-Wigner width (108\pm33) MeV; quoted decay fractions include \(\pi\pi\), (4\pi), \(\eta\eta\), \(K\bar K\), \(\eta\eta'\).
- (f_0(1710)): T-matrix pole estimate \((1680\text{–}1820)-i(50\text{–}180)\) MeV; Breit-Wigner mass (1733^{+8}_{-7}) MeV; full Breit-Wigner width (150^{+12}_{-10}) MeV. The cited summary table marks several channels as seen/not seen rather than providing numerical fractions.

These are experimental reference targets, not bare model masses and not fitted model outputs. Source: Particle Data Group, 2025 meson summary tables, pages 15 and 20:
- https://pdg.lbl.gov/2025/tables/rpp2025-sum-mesons.pdf
- https://pdg.lbl.gov/2025/tables/rpp2025-tab-mesons-light.pdf

The large (4\pi) fraction quoted for (f_0(1500)) makes a ππ/̄KK-only fit insufficient for a joint physical description. The current package does not perform such a fit.

## 8. Falsification and next implementation gates

1. **Normalization gate:** define the channel phase-space convention and dimensions of every (g_{ic}).
2. **Analyticity gate:** implement energy-dependent self-energies with the correct cuts and sheet continuation.
3. **Data gate:** use channel-resolved complex amplitudes or phase-shift/inelasticity data, not only PDG summary masses.
4. **Fit gate:** fit (f_0(1370),f_0(1500),f_0(1710)) jointly where data permit; do not identify a state as pure glueball by assumption.
5. **Prediction gate:** hold out at least one channel or production observable and predict it without refitting.
6. **BIC gate:** test the full nullspace and eigenvector conditions, not merely a small fitted width.
7. **Algebra-to-physics gate:** derive a map from the proposed vacuum algebra to (M_0), (W(E)), and Σ(E). Until that map is explicit and independently constrained, this is a phenomenological model scaffold, not a test passed by the algebraic vacuum theory.

## 9. Source lineage

The motivating source is ToV intake `SRC-VACUUM-2`, ToV PR #119, donor vm-lab PR #237, source path `analysis/VACUUM_TWO_20261203/Вакуум два.txt`, source SHA-256:

`e9463e07a1e98030d9c1d9ba7a9c06d80f3bc71ac049ad68326520a3b1dbee29`.

This report is a derived analysis artifact. It does not modify the immutable source.
