# Dark-state leakage: exact-energy control run and audit

## 1. Provenance and status

This is a deterministic 50-decimal-digit reconstruction of the supplied three-state/four-channel model. It is not a QCD fit, not a measured resonance, and not evidence for a physical QCD BIC. The historical table and the corrected exact-energy run are stored separately.

## 2. Single source of truth for the dark energy

\[
E_d=1.2-\frac{\sqrt2}{10}
=1.05857864376269049511983112758\ldots\ {\rm GeV}.
\]
The normalized dark vector is
\[
d_0=\frac{1}{\sqrt{10}}(2,-\sqrt2,-2)^T.
\]
The bright basis columns are \(U=(u_1,u_2)\), with \(U^TU=I_2\) and \(d_0d_0^T+UU^T=I_3\). The raw matrix uses \(x=0.3060660171779821\), \(y=-0.4035533905932738\), and
\[
M_0=E_dd_0d_0^T+U(U^TM_{\rm raw}U)U^T.
\]
Thus the same exact \(E_d\) is used in the mass projection, Schur equation, pole scan and limiting comparison. The script emits all these quantities from one construction.

The coupling matrix obeys \(W_0^Td_0=0\). Together with \(M_0d_0=E_dd_0\), this gives an exactly decoupled embedded state in this finite-dimensional factorized model.

## 3. Channels, loop and sheet

The four thresholds are pi-pi 0.27914 GeV; K-Kbar 0.98736 GeV; eta-eta 1.09572 GeV; eta-eta-prime 1.50564 GeV. At \(E_d\), the first two channels are open and the last two are closed.

Each momentum is evaluated as four separate square-root factors,
\[
q_c^{(0)}(z)=\frac{i}{2z}
\sqrt{m_+-z}\sqrt{m_++z}\sqrt{z-m_-}\sqrt{z+m_-},
\quad m_\pm=m_a\pm m_b,
\]
with \(q_c=s_cq_c^{(0)}\) and selected sign vector \(s=(-1,-1,+1,+1)\). No principal square root of the product of radicands is used. The loop is
\[
\Sigma_c(z)=-i\kappa^2\frac{q_c(z)}{z}
\exp[-q_c(z)^2/(4\beta^2)],\qquad \beta=0.5\ {\rm GeV},
\]
and \(\Sigma=W\,{\rm diag}(\Sigma_c)W^T\). The convention fixes \({\rm tr}\Gamma(1.7\,{\rm GeV})=0.65\,{\rm GeV}\); it is a normalization input, not a fitted physical coupling. The resulting \(\kappa=0.287913785576699010699846\ldots\).

## 4. Pole extraction

The effective inverse propagator is \(A(z)=zI-M_0-\Sigma(z)\). In the \((d_0,U)\) basis, its scalar Schur complement is \(f(z)\). The pole is solved from \(f(z_p)=0\). The full determinant is solved separately, initialized at the Schur root; a fixed seed is unreliable for very narrow poles because det(A) is poorly scaled. Residuals and root differences are recorded row by row.

The width is \(\Gamma=-2\,{\rm Im}\,z_p\). For the five tested deformations:

| epsilon | Re z_p (GeV) | Im z_p (GeV) | Gamma/epsilon^2 |
|---:|---:|---:|---:|
| 1e-2 | 1.0585795348494949572 | -3.3852022659177354e-6 | 0.0677040453183547 |
| 1e-3 | 1.0585786527278370050 | -3.3813611096699912e-8 | 0.0676272221933998 |
| 1e-4 | 1.0585786438523963190 | -3.3809750405240231e-10 | 0.0676195008104805 |
| 1e-5 | 1.0585786437635876077 | -3.3809364140510482e-12 | 0.0676187282810210 |
| 1e-6 | 1.0585786437626994663 | -3.3809325512081438e-14 | 0.0676186510241629 |

The deformation changes only the third internal row:
\[
W_{\epsilon,Gc}=W_{0,Gc}(1-\epsilon,\ 1,\ 1-\epsilon/3,\ 1)_c.
\]
The numerical sequence supports \(\Gamma=O(\epsilon^2)\) for this direction.

## 5. Direct / bright interference and asymptotics

At the pole, the decomposition is direct plus bright. The imaginary parts divided by epsilon squared sum to \(\Gamma/\epsilon^2\). The bright term is an interference correction, not a negative standalone decay width.

The exact-energy fit of the five values of \(\Gamma/\epsilon^2\) gives diagnostic interpolation coefficients:
\[
c_2=0.0676186424400236244,\quad
c_3=0.0085841436417690610,\quad
c_4=-0.0043907860008955271.
\]
The degree-four interpolation is not a rigorous remainder bound. Richardson gives
\(c_2^{(R)}=0.0676186424444143532\); the static Schur limit at epsilon \(10^{-12}\) is \(0.0676186424400322086\). Their difference is \(4.38\times10^{-12}\).

The limiting split is
\[
c_2^{\rm direct}=0.0739349835166117818,\qquad
c_2^{\rm bright}=-0.006316341076579573,
\]
whose sum is \(0.0676186424400322086\).

## 6. Audit of the earlier Ed inconsistency

The earlier table used \(E_d^{\rm old}=1.058578641840683\), whereas the stated exact expression gives \(E_d^{\rm exact}=1.0585786437626904951\ldots\). Their difference is
\[
E_d^{\rm exact}-E_d^{\rm old}
=1.92200749511983113\times10^{-9}\ {\rm GeV}.
\]
The old pole table converges to the old value, not the exact expression. The corrected run shifts the real pole positions accordingly. The old table is preserved in reported_run_snapshot.json and must not be relabelled as output of the corrected run.

The rounded raw entries \(x=0.30606602\), \(y=-0.40355339\) give a dark-eigenvector residual \(1.3932\times10^{-9}\) relative to their Rayleigh quotient. The corrected decimal inputs and exact projection remove that contamination. The earlier c2 value 0.067618642551 is historical; the corrected exact-energy coefficient is 0.0676186424400236244.

## 7. What is certified and what is not

Numerical certificates in the output include:
- mass eigenpair residual \(2.41\times10^{-51}\);
- coupling-null residual \(1.65\times10^{-51}\);
- bright-basis orthonormality residual \(2.99\times10^{-51}\);
- complete-basis residual \(2.83\times10^{-51}\);
- factorization residual \(3.94\times10^{-52}\);
- at 1.7 GeV, Im(Sigma) eigenvalues approximately \((-0.275868224864,-0.0491317751361,0)\), with dark-vector residual \(1.24\times10^{-52}\).

These are certificates for the specified model and points, not proof of global analyticity. Local cut checks support the mixed sheet at the target energy. They do not establish global branch topology, a dispersion representation, strict causality, or full \(S^\dagger S=I\).

## 8. Fano boundary

The scalar Schur-resolvent residue \(Z_p=1/f'(z_p)\) is not the full scattering residue matrix. For a simple pole, the general matrix residue requires left and right null vectors and channel vertices:
\[
r_{ab}^{(p)}=
\frac{[V_a^T(z_p)v][w^TV_b(z_p)]}
{w^T[I-\Sigma'(z_p)]v}.
\]
The present package does not compute \(v,w\), channel vertices, regular background \(B_{ab}\), or complex \(q_{ab}\). Full Fano analysis remains NOT_COMPUTED. Physical QCD interpretation remains NOT_ESTABLISHED.

## 9. Reproduction

Install mpmath 1.3.0, then run:
    python control_run.py --dps 50 --output-dir numerical-evidence
    python -m unittest -v test_control_run.py
The generated JSON and CSV files are deterministic at the declared precision. No external data are downloaded.
