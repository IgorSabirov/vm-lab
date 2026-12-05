# Target-task mapping: what the scalar-vacuum runs actually solve

**Status:** interpretation and task traceability note for the executable results in this package.  
**Run:** vm-lab Development checks, workflow run [47467523817](https://github.com/IgorSabirov/vm-lab/actions/runs/47467523817), commit `e6672224d4c4d8cb7a7e06aa390c5e60cb0c6f06` (the PR branch may subsequently advance).  
**Evidence artifact:** `scalar-vacuum-multichannel` (JSON results, pole CSV, dark-width scan CSV).  
**Source lineage:** immutable `SRC-VACUUM-2`, donor PR #237; see `analysis/VACUUM_TWO_20261203/Вакуум два.txt`.

This note links each numerical result to the research task it addresses. It deliberately distinguishes (i) a task solved inside the stated toy model, (ii) a method demonstrated but not yet applied to physical QCD, and (iii) a physical target that remains open.

## 1. Target-task matrix

| ID | Research target | Result that bears on it | What is solved now | What remains open |
|---|---|---|---|---|
| T1 | Establish the exact mathematical condition for a state embedded in an open continuum to be dark (BIC mechanism). | Two-level model: at zero mixing, (W^\dagger d=0) and (Md=E_Bd). Three-state model: (W^Td_0=0), (M_0d_0=E_dd_0), and the factorized self-energy also annihilates (d_0). | **Solved for both finite-dimensional ansätze.** A decoupled embedded eigenstate follows from the displayed null-vector and invariance conditions. | Whether QCD has the required coupling nullspace and invariant eigenvector is unknown. |
| T2 | Determine whether a dark state survives mixing between internal configurations. | In the two-level model, nonzero off-diagonal mixing removes invariance of the bare dark direction and gives the narrow pole a nonzero width. | **Solved for the two-level model.** The exact BIC is lifted when mixing is switched on. | A physical mixing matrix and its uncertainties are not supplied. |
| T3 | Quantify how a weak violation of the dark condition opens the state. | In the three-state ansatz, the imposed deformation gives (W_\epsilon^Td_0=O(\epsilon)) and (Gamma_{\rm proj}=d_0^T\Gamma d_0=O(\epsilon^2)); fitted log-log slope is 1.999999997944. | **Numerical exponent verified for this chosen deformation and projected width.** | This is not a pole-width law and the deformation is not derived from a QCD/chiral Lagrangian. |
| T4 | Establish the interference mechanism behind a Fano-like dip/profile. | The two-level amplitude has two complex poles and an exact real-axis zero at (E=m_2=1.2) in dimensionless toy units. | **The exact amplitude zero and asymmetric two-pole interference are reproduced.** | A unique textbook real (q) is not defined by this calculation; no physical channel background or phase convention has been fitted. |
| T5 | Move from an abstract two-state BIC demonstration toward the scalar-isoscalar (q\bar q\)–(gg) problem. | The three-state (N,S,G) ansatz supplies a flavour basis, four illustrative two-body channels, energy-dependent loop functions, and explicit sheet-labelled determinant-root candidates. | **A runnable coupled-channel scaffold and its diagnostics exist.** | The chosen couplings and mass matrix are illustrative. (G) is only a glueball-like basis component. This is not yet a calibrated (q\bar q\)–(gg) model. |
| T6 | Compare the scalar model with (f_0(1500)) and (f_0(1710)) phenomenology. | PDG 2025 pole/Breit–Wigner targets are stored separately; the search computes candidate roots on 16 labelled sheets. | **Reference targets and a pole-search interface are recorded.** | No fit, state assignment, glueball fraction, or physical prediction has been made. Bare matrix entries must not be equated with PDG masses. |
| T7 | Test the proposed two mass-generation mechanisms, Higgs and QCD, as distinct physical sectors. | The source note distinguishes the electroweak/Higgs mechanism from nonperturbative QCD mass generation. The present code models only a hadronic scalar resonance sector. | **Conceptual distinction is preserved; no numerical test of their joint dynamics is performed.** | A Higgs–QCD coupled dynamical model and a derivation of its map to (M_0,W,\Sigma) are absent. The spectral pair (q\bar q+gg) must not be conflated with the vacuum-mechanism pair (\mathcal V_H+\mathcal V_{\rm QCD}). |
| T8 | Connect the scalar BIC construction to the mirror-symmetry programme (#223; R130–R150). | Current package provides a candidate internal dark vector and channel-coupling matrix. | **No mirror-symmetry result is established by this run.** The outputs can serve as inputs for a later symmetry test. | The #223 involution (C'), its action on internal basis states and channel labels, and its commutation/invariance conditions have not been implemented here. No claim that (q\bar q) and (gg) are mirror partners follows from equal quantum numbers. |

## 2. Numerical evidence mapped to the tasks

### 2.1 Two-level BIC/Fano mechanism (T1, T2, T4)

For the supplied one-continuum model, (W=(1,0)^T), (M=\begin{pmatrix}1&0.15\\0.15&1.2\end{pmatrix}), and (Gamma_b=1):

- poles: (0.9810262236-0.4601303393i) and (1.2189737764-0.0398696607i);
- full pole widths: (0.9202606785) and (0.0797393215);
- amplitude zero: (E_0=1.2);
- trace-width sum: (1).

At zero mixing, the dark basis state is an exact eigenvector orthogonal to the continuum coupling. At nonzero mixing, it is no longer an eigenvector. The real-axis amplitude zero at (E=m_2) is an interference zero, not itself a BIC.

All energies and widths in this paragraph are dimensionless toy units. They are not GeV and must not be compared numerically with PDG resonance parameters.

### 2.2 Three-state coupled-channel construction (T1, T3, T5)

The illustrative channel rows obey the componentwise identity
[
g_N-\frac{g_S}{\sqrt2}-g_G=0,
]
hence
[
d_0=\frac{1}{\sqrt{10}}(2,-\sqrt2,-2)^T,\qquad W^Td_0=0.
]

For the aligned mass matrix, the candidate embedded eigenvalue is
[
E_d=1.0585786437626905\ \mathrm{GeV}.
]
It lies above the (pi\pi) and (K\bar K) thresholds and below the (eta\eta) threshold. The mass-eigenvector residual and coupling-null residual are at floating-point roundoff. Because the loop self-energy is factorized as (W\,\mathrm{diag}(\Sigma_c)W^T), it also annihilates (d_0).

This demonstrates the BIC conditions in the constructed model. The exact null relation is an ansatz identity, not a measured QCD relation.

For the imposed coupling deformation, the projected width has log-log slope
[
p=1.9999999979442182.
]
The output quantity is (d_0^T\Gamma(E)d_0), not the imaginary part of a tracked complex pole. The distinction matters: the numerical (\epsilon^2) result solves a perturbative diagnostic task, not the physical lifetime task.

### 2.3 Pole-search task (T5, T6)

The script searches all (2^4=16) sign-labelled sheets and records accepted determinant-zero candidates with residuals. The run returned candidate roots for the aligned and generic mass matrices. These are **solver candidates**, not a proven complete pole census and not a list of identified physical resonances.

The loop normalization was imposed by setting
[
\operatorname{tr}\Gamma(1.70\ \mathrm{GeV})=0.65\ \mathrm{GeV}.
]
Therefore the resulting scale is an input normalization, not a prediction or independent extraction from data.

## 3. Relation to the original source tasks

The source note `Вакуум два` posed two related but distinct research targets:

1. **Mass-generation sectors:** distinguish the electroweak/Higgs mechanism from QCD dynamical mass generation, schematically (\mathcal V_H\oplus\mathcal V_{\rm QCD}).
2. **A spectral BIC candidate:** investigate whether scalar (q\bar q) and (gg) configurations with common hadronic decay channels can form a dark collective state.

The current calculations address only the mathematical machinery for target 2, and only at toy/scaffold level. They do not demonstrate that target 1 produces target 2. In particular:
- Higgs and QCD are not represented as the two basis states of the present (N,S,G) matrix.
- (N,S,G) are internal hadronic configurations, not the two vacuum mass-generation mechanisms.
- A glueball-like basis vector is not proof of a pure glueball state.
- A dark vector generated by an imposed linear dependence among coupling rows is not evidence that QCD amplitudes obey that dependence.

## 4. Explicit non-results and physical gates

The following targets remain **OPEN**:

1. **Physical channel couplings:** obtain channel-resolved amplitudes, phases and covariance matrices for the scalar-isoscalar sector.
2. **Complete channel content:** incorporate the important (4\pi) sector and its multi-body substructure; a two-body-only model is insufficient for a joint description where the (4\pi) fraction is large.
3. **Analytic self-energy:** use a dispersive construction with justified subtraction constants and controlled continuation across each physical cut.
4. **Fit protocol:** fit relevant resonances jointly, distinguish pole positions from Breit–Wigner parameters, publish residuals/covariances, and hold out at least one channel or observable.
5. **BIC falsification:** test whether the fitted physical (W(E)^\dagger d=0) and the full Hermitian effective operator preserves the same vector. A small fitted width alone is insufficient.
6. **Fano extraction:** define the coherent background and phase convention before extracting a channel-specific (q), or report the full complex amplitude without forcing a single-(q) representation.
7. **Higgs–QCD bridge:** derive, rather than assume, any map from the two mass-generation sectors to the hadronic parameters (M_0,W(E),\Sigma(E)).
8. **#223 mirror bridge:** define an explicit involution on the physical internal and channel spaces and test its action on the Hamiltonian, couplings and observables. Do not infer mirror partnership from matching (I,J^{PC}) alone.

## 5. Decision

**What this run closes:** reproducible finite-dimensional demonstrations of (a) a BIC nullspace plus invariant-eigenvector condition, (b) BIC lifting by mixing, (c) a chosen-deformation projected-width exponent of two, and (d) a two-pole interference zero/profile.

**What this run advances but does not close:** a computational scaffold for the scalar-isoscalar (N/S/G) coupled-channel problem and its future comparison with (f_0) data.

**What it does not solve:** a physical QCD BIC, a glueball assignment, the Higgs–QCD mass-generation bridge, or the #223 mirror-symmetry relation.

No source data are changed by this note. No PR is merged by this change.
