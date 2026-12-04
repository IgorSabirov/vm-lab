# Open gaps and falsification conditions

This list is part of the result, not an appendix to be silently dropped.

## A. Exact old verifier domain
The old `ADD_NEIGHBOR_SYNTHESIS_20261117/verify.py` uses a set-based canonical form. On cycles with pairwise distinct names it is complete up to cyclic rotation. If names repeat, set canonicalization can erase multiplicity and order. The newer C1 engines validate unique active names and A1, but the old verifier does not call those validators. **Open:** run A1/unique-name checks over the exact old verifier's finite C1/C2 domain and state the resulting domain precisely.

## B. Canonical finite-ring encoding
Appendix D's integer index specifies windows in the name construction; it does not automatically select a canonical basepoint for a cyclic ring. **Open:** specify a basepoint/anchor, a length code, padding, and the action of cyclic rotation before embedding finite rings into ℤ_2.

## C. One simultaneous representation map
The current evidence consists of separate maps:
- labels: ψ R = Frob² ψ;
- names: finite binary paths → ℤ_2 cylinders;
- graph topology: ordered-ring / explicit-incidence equivalence on tested finite domains.

**Open:** construct one Φ on names + adjacency + labels and verify:
```
Phi R = sigma^2 Phi
Phi I_2 = I_{2,p} Phi
Phi Q = Q_p Phi
```
with all maps and domains defined. A label conjugacy alone is not enough.

## D. Bruhat–Tits geometry
The binary cylinder tree is a rooted binary sector of T_3 after choosing a root and boundary end. It is not all of T_3 and is not the degree-5 BT tree of the unramified quadratic extension K_2. **Open:** map each name to an actual homothety class of ℤ_2-lattices, preserve adjacency, and prove the claimed embedding/fixed-subtree relation.

## E. Dynamics and spectral layer
A permutation of a countable configuration set gives a unitary permutation representation on ℓ²(X), but that Hilbert-space representation is an added mathematical construction, not a quantum model supplied by the source paper. A Sorkin decoherence functional additionally requires a state, class operators, event algebra, and registration rule. Do not identify `nf`, `df`, local-window entropy, or R149 phases with a spectral measure.

## F. Asymptotics
The source paper's Θ(√n) theorem concerns its stated original dynamics. It is not transferred to the author-clarified A implementation by the finite checks in this package. A transfer proof or a separate asymptotic proof is required.

## G. Falsification / stop conditions
1. If the proposed Φ fails to preserve adjacency on any valid A1 graph, the claimed simultaneous representation is false as stated.
2. If a claimed ℚ_2 encoding depends on a noncanonical cyclic anchor, report the dependence rather than suppressing it.
3. If repeated names enter the verifier domain, set-based canonicalization must be replaced or its domain restricted.
4. If the BT map does not preserve lattice adjacency, call it a boundary/cylinder visualization, not a BT embedding.
5. No global or physical claim is upgraded by finite enumeration alone.
