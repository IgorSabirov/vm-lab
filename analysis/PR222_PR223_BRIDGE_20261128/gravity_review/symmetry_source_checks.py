#!/usr/bin/env python3
"""Exact finite checks for the symmetry/source claims in the supplied gravity review.

Run: python audit.py [--output RESULTS.json]
Dependency: SymPy. All equalities below use exact integers/rationals/sqrt(2).

Scope: the 12-state F,C,T register is reconstructed literally from the first
user attachment. The descent and energy examples are explicitly labelled
minimal counterexamples, not substituted physical operators from the corpus.
No gravitational equation, stress tensor, calibration or cosmology is assumed.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import sympy as s


def equal(a, b):
    return all(s.simplify(x) == 0 for x in a - b)


def comm(a, b):
    return a * b - b * a


def norm2(a):
    return s.simplify(s.trace(a.H * a))


def expect(rho, operator):
    return s.simplify(s.trace(rho * operator))


def enc(value):
    if isinstance(value, dict):
        return {str(k): enc(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [enc(v) for v in value]
    if isinstance(value, bool) or value is None or isinstance(value, str):
        return value
    if isinstance(value, int) or isinstance(value, s.Integer):
        return int(value)
    if isinstance(value, s.Basic):
        return str(value)
    raise TypeError(type(value))


def run():
    I = s.eye(2)
    X = s.Matrix([[0, 1], [1, 0]])
    Z = s.diag(1, -1)
    P0 = s.diag(1, 0)
    N = s.diag(0, 1)
    kron = s.kronecker_product
    checks = {}

    # Canonical smallest witness for WqK != 0 despite WK = 0.
    W = s.Matrix([[1, 1]]) / s.sqrt(2)
    Kker = s.Matrix([[1], [-1]]) / s.sqrt(2)
    q = Z
    P = W.H * W
    checks["descent"] = {
        "WWdagger_equals_I": equal(W * W.H, s.eye(1)),
        "WK_equals_0": equal(W * Kker, s.zeros(1, 1)),
        "KdaggerK_equals_I": equal(Kker.H * Kker, s.eye(1)),
        "WqK_equals_I": equal(W * q * Kker, s.eye(1)),
        "WqWdagger_equals_0": equal(W * q * W.H, s.zeros(1, 1)),
        "q_does_not_descend": norm2(W * q * (I - P)) != 0,
        "q_squared_descends": equal(W * q**2, W),
        "q_squared_has_reduced_operator_I": equal(W * q**2 * W.H, s.eye(1)),
    }
    descent = {
        "scope": "Minimal canonical coisometry witness, not the full 24-state corpus W.",
        "W": "(1,1)/sqrt(2)",
        "K_kernel": "(1,-1)^T/sqrt(2)",
        "q": "diag(1,-1)",
        "operator_descent_criterion": "W O = O_bar W; equivalently W O (I-W^dagger W)=0 for WW^dagger=I",
        "q_descent_residual_norm_squared": norm2(W * q * (I - P)),
        "q_squared_descent_residual_norm_squared": norm2(W * q**2 * (I - P)),
        "conclusion": "Failure of q to descend does not force every candidate source built from q to fail. q^2 descends exactly.",
    }

    # Literal W+, Q6 and block formulae from REGISTER_PROOF.md, source
    # fcc006b30e120fb536eba09288deeaf2dc42f167. This strengthens the minimal
    # example without replacing the named-register operators by arbitrary ones.
    W6 = s.Matrix([[1,0,0,1,0,0], [0,0,1,0,1,0], [0,1,0,0,0,1]]) / s.sqrt(2)
    Q6 = s.diag(1,1,1,-1,-1,-1)
    K6ker = Q6 * W6.H
    W24 = s.diag(W6, W6, W6, W6)
    Q24 = s.diag(Q6, Q6, -Q6, -Q6)
    D24 = s.diag(s.eye(12), -s.eye(12))
    D12 = s.diag(s.eye(6), -s.eye(6))
    S6 = s.zeros(6)
    for j, image in enumerate([2,0,1,4,5,3]):
        S6[image,j] = 1
    M3 = s.Matrix([[0,0,1], [1,0,0], [0,1,0]])
    F12named = s.BlockMatrix([[s.zeros(6), S6], [s.eye(6), s.zeros(6)]]).as_explicit()
    F24named = s.diag(F12named, F12named)
    F6reduced = s.BlockMatrix([[s.zeros(3), M3], [s.eye(3), s.zeros(3)]]).as_explicit()
    F12reduced = s.diag(F6reduced, F6reduced)
    C24named = s.BlockMatrix([[s.zeros(12), s.eye(12)], [s.eye(12), s.zeros(12)]]).as_explicit()
    H24candidate = 2*s.eye(24)-F24named-F24named.T
    H12candidate = 2*s.eye(12)-F12reduced-F12reduced.T
    rho24 = s.eye(24)/24
    vacuum24 = s.ones(24)/24
    checks["literal_named_register"] = {
        "W6_coisometry": equal(W6*W6.H, s.eye(3)),
        "W6_K6_equals_zero": equal(W6*K6ker, s.zeros(3)),
        "K6_orthonormal": equal(K6ker.H*K6ker, s.eye(3)),
        "W6_Q6_K6_equals_I": equal(W6*Q6*K6ker, s.eye(3)),
        "W24_coisometry": equal(W24*W24.H, s.eye(12)),
        "q24_squared_descends_to_I12": equal(W24*Q24**2, W24),
        "d24_descends_to_d12": equal(W24*D24, D12*W24),
        "literal_F_intertwiner": equal(W24*F24named, F12reduced*W24),
        "C24_commutes_F24": equal(comm(C24named,F24named), s.zeros(24)),
        "nonconstant_H_candidate_descends": equal(W24*H24candidate,H12candidate*W24) and H24candidate != 2*s.eye(24),
        "H_candidate_C_even": equal(comm(C24named,H24candidate),s.zeros(24)),
        "rho24_C_symmetric": equal(C24named*rho24*C24named,rho24),
        "vacuum24_C_symmetric": equal(C24named*vacuum24*C24named,vacuum24),
        "positive_excitation_over_vacuum": expect(rho24,H24candidate)==2 and expect(vacuum24,H24candidate)==0,
    }
    literal_named = {
        "source_commit": "fcc006b30e120fb536eba09288deeaf2dc42f167",
        "source": "REGISTER_PROOF.md sections 2-5, copied in task workspace",
        "physical_assignment": "None. H_candidate is a constructed dimensionless observable, not asserted to be the physical K_phi or stress tensor.",
        "W24_shape": [12,24],
        "q_squared_reduced_operator": "I12",
        "H_candidate": "2I-F-F^dagger; nonconstant, positive semidefinite for unitary F",
        "reduced_H_candidate": "2I-F_reduced-F_reduced^dagger",
        "C_symmetric_excited_energy": expect(rho24,H24candidate),
        "C_symmetric_vacuum_energy": expect(vacuum24,H24candidate),
        "conclusion": "On the literal named-register quotient, q fails to descend while q^2 and a nonconstant C-even function of F do descend. Which observable gravitates remains an additional physical question.",
    }

    # A nonconstant C-even excitation energy, referenced to a fixed vacuum.
    # Order of tensor factors: mirror sign, occupation.
    C4 = kron(X, I)
    q4 = kron(Z, N)
    omega = s.Integer(3)
    H4 = omega * kron(I, N)
    rho4 = kron(I / 2, N)
    vac4 = kron(I / 2, P0)
    checks["even_source"] = {
        "rho_normalized": s.trace(rho4) == 1,
        "rho_C_symmetric": equal(C4 * rho4 * C4, rho4),
        "vacuum_C_symmetric": equal(C4 * vac4 * C4, vac4),
        "q_C_odd": equal(C4 * q4 * C4, -q4),
        "H_C_even": equal(C4 * H4 * C4, H4),
        "H_is_nonconstant": len(set(H4.diagonal())) > 1,
        "H_equals_omega_q_squared": equal(H4, omega * q4**2),
        "odd_expectation_zero": expect(rho4, q4) == 0,
        "positive_energy_above_vacuum": expect(rho4, H4) - expect(vac4, H4) == omega,
    }
    even_source = {
        "scope": "Exact counterexample to a necessary C-breaking preparation for a C-even excitation energy. Not a derived stress tensor.",
        "H": "omega * I_mirror tensor |1><1|; omega=3",
        "rho": "I_mirror/2 tensor |1><1|",
        "vacuum_rho": "I_mirror/2 tensor |0><0|",
        "mean_q": expect(rho4, q4),
        "mean_q_squared": expect(rho4, q4**2),
        "excited_energy": expect(rho4, H4),
        "vacuum_energy": expect(vac4, H4),
        "conclusion": "C symmetry forces C-odd expectations to vanish; it does not force C-even energy or occupation to vanish.",
    }

    # If 'source' means energy transfer rather than existing energy: a closed,
    # energy-conserving swap with an explicitly included reservoir suffices.
    swap = s.Matrix([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]])
    C8 = kron(X, I, I)
    U8 = kron(I, swap)
    HX = omega * kron(I, N, I)
    HR = omega * kron(I, I, N)
    before = kron(I / 2, P0, N)
    after = U8 * before * U8.H
    checks["symmetric_transfer"] = {
        "unitary": equal(U8.H * U8, s.eye(8)),
        "U_C_symmetric": equal(comm(U8, C8), s.zeros(8)),
        "before_C_symmetric": equal(C8 * before * C8, before),
        "after_C_symmetric": equal(C8 * after * C8, after),
        "total_energy_conserved_operator": equal(comm(U8, HX + HR), s.zeros(8)),
        "X_energy_increases": expect(after, HX) - expect(before, HX) == omega,
        "reservoir_pays_exactly": expect(after, HR) - expect(before, HR) == -omega,
    }
    symmetric_transfer = {
        "scope": "Counterexample only: the reservoir and its excitation are explicit new physical inputs. Mirroring alone creates no energy.",
        "X_before": expect(before, HX),
        "X_after": expect(after, HX),
        "reservoir_before": expect(before, HR),
        "reservoir_after": expect(after, HR),
        "total_before": expect(before, HX + HR),
        "total_after": expect(after, HX + HR),
    }

    # Alternative mirror labels are a direct sum; two simultaneously present
    # subsystems use a tensor product. Normalize every density matrix.
    h = s.diag(0, 2)
    rho = s.diag(s.Rational(1, 4), s.Rational(3, 4))
    h_direct = s.diag(h, h)
    rho_direct = s.diag(rho / 2, rho / 2)
    h_tensor = kron(h, I) + kron(I, h)
    rho_tensor = kron(rho, rho)
    E = expect(rho, h)
    checks["doubling"] = {
        "all_states_normalized": all(s.trace(r) == 1 for r in (rho, rho_direct, rho_tensor)),
        "direct_sum_C_symmetric": equal(C4 * rho_direct * C4, rho_direct),
        "tensor_state_swap_symmetric": equal(swap * rho_tensor * swap, rho_tensor),
        "direct_sum_energy_unchanged": expect(rho_direct, h_direct) == E,
        "tensor_sum_energy_doubled": expect(rho_tensor, h_tensor) == 2 * E,
    }
    doubling = {
        "single_energy": E,
        "normalized_direct_sum_energy": expect(rho_direct, h_direct),
        "tensor_sum_energy": expect(rho_tensor, h_tensor),
        "conclusion": "A normalized alternative-sector duplication does not double mean energy. Two actual subsystems with additive Hamiltonian do. Neither case requires asymmetric preparation. Energy density still requires a volume prescription.",
    }

    # Literal arithmetic register from the first supplied script.
    def mul(x, y):
        a, b = x
        c, d = y
        return ((a*c + b*d) % 4, (a*d + b*c + b*d) % 4)

    units = [(a, b) for a in range(4) for b in range(4) if (a*a + a*b - b*b) % 2]
    idx = {x: i for i, x in enumerate(units)}

    def permutation(mapping):
        out = s.zeros(len(units))
        for x in units:
            out[idx[mapping(x)], idx[x]] = 1
        return out

    F = permutation(lambda x: mul((0, 1), x))
    C = permutation(lambda x: ((-x[0]) % 4, (-x[1]) % 4))
    T = permutation(lambda x: next(y for y in units if mul(x, y) == (1, 0)))
    eps = {}
    for sign in (1, -1):
        x = (sign % 4, 0)
        for _ in range(6):
            eps[x] = sign
            x = mul((0, 1), x)
    d12 = s.diag(*[eps[x] for x in units])
    # This K_alt is explicitly a countermodel, not the corpus physical K_phi.
    K_alt = (3 * s.eye(12) - d12) / 2
    K_mirror = C * K_alt * C.H
    checks["literal_register_countermodel"] = {
        "F_order_6": equal(F**6, s.eye(12)),
        "C_involution": equal(C**2, s.eye(12)),
        "C_commutes_F": equal(comm(C, F), s.zeros(12)),
        "d_C_odd": equal(C * d12 * C, -d12),
        "K_alt_commutes_F": equal(comm(K_alt, F), s.zeros(12)),
        "K_alt_does_not_commute_C": norm2(comm(K_alt, C)) != 0,
        "global_trace_powers_invariant_under_conjugation": all(s.trace(K_alt**n) == s.trace(K_mirror**n) for n in range(1, 5)),
        "T_involution": equal(T**2, s.eye(12)),
        "T_reverses_F": equal(T * F * T, F.T),
    }
    literal_register = {
        "scope": "F,C,T and epsilon are the exact 12-unit arithmetic register. K_alt is an intentionally separate countermodel.",
        "K_alt": "(3I-d)/2; eigenvalue 1 on epsilon=+1, eigenvalue 2 on epsilon=-1",
        "commutator_C_K_alt_norm_squared": norm2(comm(C, K_alt)),
        "positive_sector_spectrum": [1] * 6,
        "negative_sector_spectrum": [2] * 6,
        "conclusion": "Even on the literal F,C register, [C,F]=0 and [K,F]=0 do not imply [C,K]=0. A physical K must be supplied and tested. Global spectral traces are invariant under conjugating K; fixed-apparatus state readouts require a separate covariance/symmetry condition.",
    }

    # Theta(v)=T conjugate(v): existence of antiunitarity is not the missing gate.
    vec = s.Matrix([s.Integer(j + 1) + s.I * (j % 3) for j in range(12)])

    def theta(v):
        return T * s.conjugate(v)

    checks["antiunitary"] = {
        "Theta_is_antilinear_on_i": equal(theta(s.I * vec), -s.I * theta(vec)),
        "Theta_square_plus_I": equal(theta(theta(vec)), vec),
        "Theta_norm_preserving": s.simplify((theta(vec).H * theta(vec))[0] - (vec.H * vec)[0]) == 0,
        "Theta_reverses_F": equal(theta(F * theta(vec)), F.T * vec),
    }
    antiunitary = {
        "Theta": "T composed with coefficient conjugation on the literal 12-register",
        "square": 1,
        "conclusion": "Formal antiunitarity exists. This does not establish physical time reversal, CPT, spin, locality, a field algebra or cosmology. Absence of Kramers degeneracy is not by itself a general obstruction to CPT.",
    }

    # Signature invariance is a coarse congruence statement, not an automatic
    # theorem about a distinct, unmapped internal charge C or d.
    g = s.diag(-1, 2, 3)
    reflection = s.diag(-1, 1, 1)
    g_other = s.diag(-4, 5, 6)
    inertia = lambda a: [sum(bool(x > 0) for x in a.diagonal()), sum(bool(x < 0) for x in a.diagonal()), sum(bool(x == 0) for x in a.diagonal())]
    checks["signature"] = {
        "time_coordinate_reflection_preserves_metric_example": equal(reflection.T * g * reflection, g),
        "same_inertia_can_have_different_spectrum": inertia(g) == inertia(g_other) and list(g.diagonal()) != list(g_other.diagonal()),
    }
    signature = {
        "inertia_order": "positive, negative, zero",
        "g_inertia": inertia(g),
        "g_other_inertia": inertia(g_other),
        "g_spectrum": list(g.diagonal()),
        "g_other_spectrum": list(g_other.diagonal()),
        "conclusion": "Time-coordinate reflection invariance of inertia does not identify that reflection with the corpus C or d. A carrier map and an equivariance statement are required.",
    }

    all_pass = all(bool(v) for group in checks.values() for v in group.values())
    assert all_pass, checks
    return enc({
        "status": "PASS_EXACT_FINITE_COUNTEREXAMPLES",
        "arithmetic": "SymPy exact integer/rational/radical arithmetic",
        "scope": "Bounded audit of logical necessity claims. No physical gravity, source or calibration status is upgraded.",
        "checks": checks,
        "descent": descent,
        "literal_named_register": literal_named,
        "even_source": even_source,
        "symmetric_energy_transfer": symmetric_transfer,
        "doubling": doubling,
        "literal_register_countermodel": literal_register,
        "antiunitary": antiunitary,
        "signature": signature,
        "all_pass": all_pass,
    })


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", default="RESULTS.json")
    args = parser.parse_args()
    result = run()
    output = Path(args.output)
    output.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"status": result["status"], "checks": sum(len(v) for v in result["checks"].values()), "output": str(output)}, ensure_ascii=False))
