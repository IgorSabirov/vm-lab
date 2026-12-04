# C1/C2 → p-adic bridge: reproducible research package

**Status:** research / finite verification. This package does not claim a completed global p-adic model of the source dynamics.

Pinned source tree: `9f57d11a156bdccf9baeebb288989b3c75938ae1`  
Branch: `research/padic-c1-c2-bridge-20261205`

## 1. What is being added

This package collects three distinct constructions and keeps their interfaces explicit:

1. **C1 named-ring dynamics.** Reproduction harness for the two independent implementations already stored in `analysis/ADD_C1_AUTHOR_REPRO_20261116/`. It does not replace those engines.
2. **C2 arithmetic mirror.** An exhaustive finite-field check that four-bit reversal on the 16-symbol alphabet is conjugate to Frobenius squared on \(\mathbb F_{16}\) under a specified \(\mathbb F_2\)-linear coordinate map.
3. **Name algebra as 2-adic cylinders.** A concrete embedding of finite binary name paths into clopen balls of \(\mathbb Z_2\), with prefix-free disjointness and the isometry of path complement.

The semilinear fixed-point audit is included as a separate negative result. It rules out one proposed arithmetic realization, not all possible p-adic encodings.

## 2. Reproduce

Requires Python 3.10+; only the standard library is used.

```sh
python verify_c1_repro.py
python verify_frob.py
python verify_cylinders.py
python verify_semilinear.py
```

Run from this directory. The C1 harness imports the pinned sibling engines by relative path and checks the same finite state domain described below. It prints the observed counts; it does not rewrite source engines or run VM production jobs.

## 3. C1: finite implementation evidence

Canonical source files:
- `../ADD_C1_AUTHOR_REPRO_20261116/ring_engine.py` — ordered-ring implementation.
- `../ADD_C1_AUTHOR_REPRO_20261116/graph_engine.py` — explicit graph/incidence implementation.
- `../ADD_C1_AUTHOR_REPRO_20261116/REPORT_BLOCK1.md` — frozen corpus and P_raw/P_ring/A distinction.

The earlier independent reproduction recorded:
- 336 words in \(\bigcup_{n=2}^{4}\{0,1,2,3\}^n\);
- both validators accepted all forward/backward outputs;
- \(Q^2=\tau\), \(BQB=Q^{-1}\), \(I^2=\mathrm{id}\) and \(F^{-1}F=FF^{-1}=\mathrm{id}\) on that finite domain;
- 643 named states in the depth-6 closure from all 64 length-3 seeds under forward/backward;
- ring and graph snapshots agreed on the tested outputs.

These are finite implementation checks for the author-clarified A version. They are not a proof for arbitrary finite/infinite graphs and do not establish the paper's asymptotic theorem for A.

## 4. C2: exact finite-field conjugacy

Use
\[
\mathbb F_{16}=\mathbb F_2[x]/(x^4+x+1),
\]
with \(x\) encoded by integer 2 and \(\beta=x^3\) encoded by 8.

The Frobenius orbit is \((8,12,15,10)\). In the coordinate order \((\beta,\beta^2,\beta^8,\beta^4)=(8,12,10,15)\), define
\[
\psi(s_0,s_1,s_2,s_3)=s_0\beta+s_1\beta^2+s_2\beta^8+s_3\beta^4,
\]
where addition and multiplication are in \(\mathbb F_{16}\).

For all 16 labels, the executable check verifies
\[
\psi(\operatorname{rev}_4(s))=\psi(s)^4,
\]
equivalently \(\psi R=\operatorname{Frob}^2\psi\).

The chosen \(\beta=x^3\) is a normal element of multiplicative order 5, **not** a primitive element of \(\mathbb F_{16}^{\times}\). Exhaustive enumeration finds 8 normal elements and 8 compatible coordinate permutations for each, i.e. 64 identifications in this restricted normal-basis/permutation class.

This is an exact conjugacy on the label alphabet. It does **not** mean that the original source alphabet already carried field multiplication: the field structure is transported onto the 4-bit vector space by the chosen isomorphism.

## 5. 2-adic name cylinders

For each atom c, take a separate copy \(\mathbb Z_2^{(c)}\). Encode a path \(t=(\epsilon_0,\ldots,\epsilon_{m-1})\) by
\[
a(t)=\sum_{i=0}^{m-1}\epsilon_i2^i,\qquad
B(c,t)=a(t)+2^m\mathbb Z_2^{(c)}.
\]

Appending \(l=0\) or \(r=1\) gives the exact disjoint split
\[
B(c,t.l)\sqcup B(c,t.r)=B(c,t).
\]

A1 (prefix-free / no overlapping descendant cones) therefore maps to disjointness of the corresponding cylinders. Complementing every path bit is represented by \(z\mapsto-1-z\), which is a 2-adic isometry because differences are unchanged.

This construction is a 2-adic topological realization of the name algebra. It is not a map from every name to a BT lattice class and is not the full Bruhat–Tits tree.

## 6. Semilinear no-go: scope

The script enumerates all 60 maps \(x\mapsto cx^{2^j}\), with \(c\ne0\) in \(\mathbb F_{16}\) and \(j=0,1,2,3\). Their fixed-point counts are 16, 4, 2, or 1; none has 8. Consequently the 16-label extension of the C1 bit-flip, which has 8 fixed labels, cannot be conjugate to a map in this semilinear class. The 4-label C1 flip has 2 fixed labels; do not confuse the two domains.

This does not exclude arbitrary continuous maps, arbitrary p-adic spaces, or other encodings.

## 7. What remains open

See `OPEN_GAPS.md`. The decisive missing object is one map preserving names, adjacency, labels, and dynamics simultaneously. Until it exists, C1, C2, and the cylinder embedding remain verified local layers rather than one unified p-adic model.
