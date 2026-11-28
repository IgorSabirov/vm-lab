#!/usr/bin/env python3
"""Exact audit of the R146 geometry/arithmetic claims in the supplied Qwen review.

This is a finite/symbolic mathematical audit. It does not construct a physical
gravity model, fix an energy scale, or change the status of an external donor.
Requires SymPy. Run: python audit_gravity_arithmetic.py --output RESULTS.json
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.domains import ZZ


INPUT_REFERENCES = [
    {
        "uploaded_name": "Вставленный текст(20261128-152521).txt",
        "sha256": "d62c25421daf3953b5555a6bc43f220a627f00e38d04957528630f97c4178e8c",
        "role": "Qwen finite audit scripts and pasted results",
    },
    {
        "uploaded_name": "Вставленный текст(20261128-153029).txt",
        "sha256": "af18c20f4de8f117b50697c8fb331a0ba60191fe18ebb5df9c12c123b3a75772",
        "role": "Qwen gravity-cut prose reviewed here",
    },
]


def smatrix(matrix):
    return [[str(sp.simplify(x)) for x in row] for row in matrix.tolist()]


def imatrix(matrix):
    return [[int(x) for x in row] for row in matrix.tolist()]


def geometry_audit():
    u, v, z = sp.symbols("u v z", real=True)
    b = sp.symbols("b", positive=True)
    coords = (u, v, z)
    metric = sp.diag(sp.exp(-2*z), sp.exp(2*z), b)
    inverse = metric.inv()
    dim = len(coords)

    # Convention: R_ij = d_k Gamma^k_ij - d_j Gamma^k_ik
    #                    + Gamma^k_ij Gamma^l_kl - Gamma^l_ik Gamma^k_jl.
    gamma = [
        [
            [
                sp.simplify(sum(
                    inverse[a, ell] * (
                        sp.diff(metric[ell, c], coords[d])
                        + sp.diff(metric[ell, d], coords[c])
                        - sp.diff(metric[c, d], coords[ell])
                    ) / 2
                    for ell in range(dim)
                ))
                for d in range(dim)
            ]
            for c in range(dim)
        ]
        for a in range(dim)
    ]
    ricci = sp.zeros(dim)
    for i in range(dim):
        for j in range(dim):
            ricci[i, j] = sp.simplify(sum(
                sp.diff(gamma[k][i][j], coords[k])
                - sp.diff(gamma[k][i][k], coords[j])
                + sum(
                    gamma[k][i][j] * gamma[ell][k][ell]
                    - gamma[ell][i][k] * gamma[k][j][ell]
                    for ell in range(dim)
                )
                for k in range(dim)
            ))
    scalar = sp.simplify(sum(
        inverse[i, j] * ricci[i, j]
        for i in range(dim) for j in range(dim)
    ))
    expected_ricci = sp.diag(0, 0, -2)
    assert ricci == expected_ricci
    assert sp.simplify(scalar + 2/b) == 0

    reflection = sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, -1]])
    metric_at_image = metric.subs(z, -z)
    isometry_residual = sp.simplify(reflection.T * metric_at_image * reflection - metric)
    assert isometry_residual == sp.zeros(dim)
    assert reflection.det() == 1

    b0, t = sp.symbols("b0 t", real=True)
    flowing_metric = metric.subs(b, b0 + 4*t)
    flow_residual = sp.simplify(sp.diff(flowing_metric, t) + 2*ricci)
    assert flow_residual == sp.zeros(dim)

    return {
        "status": "EXACT_SYMBOLIC_PASS",
        "metric": smatrix(metric),
        "inverse_metric": smatrix(inverse),
        "nonzero_christoffel_symbols": {
            f"Gamma^{coords[a]}_{{{coords[c]}{coords[d]}}}": str(gamma[a][c][d])
            for a in range(dim) for c in range(dim) for d in range(dim)
            if gamma[a][c][d] != 0
        },
        "ricci_tensor": smatrix(ricci),
        "scalar_curvature": str(scalar),
        "positive_b_curvature_is_nonzero": True,
        "reflection_jacobian": imatrix(reflection),
        "reflection_determinant": int(reflection.det()),
        "isometry_for_every_positive_b": True,
        "ricci_flow": {
            "equation": "partial_t g = -2 Ric(g)",
            "b(t)": "b0 + 4*t",
            "domain": "b0 + 4*t > 0",
            "exact_residual": smatrix(flow_residual),
            "reflection_reverses_flow_parameter": False,
        },
        "scalar_laplacian_local_heat_a2_density_without_prefactor": str(sp.simplify(scalar/6)),
        "heat_density_convention": "a2 density = (4*pi)^(-d/2) * (R/6) dvol for the pure scalar Laplacian on a smooth boundaryless manifold",
        "scope": [
            "Three-dimensional positive-definite Riemannian metric; not Lorentzian spacetime.",
            "Exact local geometry; a global heat trace additionally needs a compact quotient or trace regularization.",
            "A compact quotient also needs the chosen lattice and gluing to be respected.",
            "Ricci-flow parameter t is not identified with physical time.",
            "The isometry does not fix b or an independent dimensional energy/length anchor.",
        ],
    }


def mul(x, y):
    a, b = x
    c, d = y
    return a*c + b*d, a*d + b*c + b*d


def power(x, n):
    result = (1, 0)
    for _ in range(n):
        result = mul(result, x)
    return result


def norm(x):
    a, b = x
    return a*a + a*b - b*b


def arithmetic_audit():
    matrix = sp.Matrix([[1, 1], [1, 0]])
    galois = sp.Matrix([[-1, 0], [1, 1]])
    monodromy = matrix**2
    identity = sp.eye(2)
    assert galois**2 == identity
    assert galois*matrix*galois == -matrix.inv()
    assert galois*monodromy*galois == monodromy.inv()
    assert monodromy**3 - identity == 4*matrix**3

    phi_mod2_orbit = [tuple(x % 2 for x in power((0, 1), k)) for k in range(3)]
    phi_mod4_orbit = [tuple(x % 4 for x in power((0, 1), k)) for k in range(6)]
    assert len(set(phi_mod2_orbit)) == 3
    assert tuple(x % 2 for x in power((0, 1), 3)) == (1, 0)
    assert len(set(phi_mod4_orbit)) == 6
    assert tuple(x % 4 for x in power((0, 1), 6)) == (1, 0)
    assert (3, 0) not in phi_mod4_orbit  # -1 is not any power of phi modulo 4.

    lucas = [2, 1]
    for _ in range(2, 25):
        lucas.append(lucas[-1] + lucas[-2])
    rows = []
    for n in range(1, 13):
        phi_power = power((0, 1), 2*n)
        minus = (phi_power[0]-1, phi_power[1])
        plus = (phi_power[0]+1, phi_power[1])
        minus_norm, plus_norm = norm(minus), norm(plus)
        assert minus_norm == 2-lucas[2*n]
        assert plus_norm == 2+lucas[2*n]
        minus_mod2 = all(x % 2 == 0 for x in minus)
        plus_mod2 = all(x % 2 == 0 for x in plus)
        assert minus_mod2 == plus_mod2 == (n % 3 == 0)
        minus_mod4 = all(x % 4 == 0 for x in minus)
        plus_mod4 = all(x % 4 == 0 for x in plus)
        assert minus_mod4 == (n % 3 == 0)
        assert not plus_mod4
        rows.append({
            "n": n,
            "periodic_order": abs(minus_norm),
            "sign_twisted_order": plus_norm,
            "canonical_F4_factor_both": minus_mod2,
            "canonical_mod4_factor_periodic": minus_mod4,
            "canonical_mod4_factor_sign_twisted": plus_mod4,
        })

    # Exact matrix identities explain the minus sign induced by identifying
    # torus fixed points with a lattice cokernel. They are stronger than
    # merely comparing the cardinalities or abstract abelian groups.
    cokernel_rows = []
    for n in (2, 3, 6):
        for eta in (1, -1):
            boundary = monodromy**n - eta*identity
            induced = sp.simplify(boundary*galois*boundary.inv())
            assert induced == -eta*monodromy**n*galois
            assert induced + galois == -eta*boundary*galois
            diagonal = smith_normal_form(boundary, domain=ZZ)
            cokernel_rows.append({
                "n": n,
                "eta": eta,
                "boundary_convention": "B=A^n-eta*I; eta=+1 periodic, eta=-1 sign-twisted",
                "B": imatrix(boundary),
                "determinant": int(boundary.det()),
                "smith_invariants": [abs(int(diagonal[i, i])) for i in range(2)],
                "induced_reverser_on_lattice": imatrix(induced),
                "congruence": "B*P*B^(-1) = -P mod B*Z^2",
                "congruence_exact_witness": imatrix(-eta*galois),
            })

    # At n=2 the periodic cokernel is F5 as an additive group; the row
    # (1,2) identifies its residue. P induces +id, whereas the geometric
    # reverser transferred through theta induces -P and therefore -id.
    quotient_row = sp.Matrix([[1, 2]])
    boundary2 = monodromy**2 - identity
    assert all(int(x) % 5 == 0 for x in quotient_row*boundary2)
    assert quotient_row*galois == quotient_row
    return {
        "status": "EXACT_INTEGER_PASS",
        "M_phi_in_basis_phi_1": imatrix(matrix),
        "P_G": imatrix(galois),
        "A": imatrix(monodromy),
        "M_conjugacy": "P_G*M*P_G = -M^(-1)",
        "A_conjugacy": "P_G*A*P_G = A^(-1)",
        "period3_identity": "A^3-I=4*M^3; M^3 unimodular",
        "tower_rows": rows,
        "phi_power_orbit_mod2": phi_mod2_orbit,
        "phi_power_orbit_mod4": phi_mod4_orbit,
        "all_n_factor_proof": {
            "mod2": "ord(phi mod 2)=3; phi^(2n)+/-1 vanish iff 3 divides n",
            "mod4_periodic": "ord(phi mod 4)=6; phi^(2n)-1 vanishes iff 3 divides n",
            "mod4_sign_twisted": "-1 is not in <phi> mod 4; phi^(2n)+1 never vanishes",
            "factor_scope": "canonical O-algebra quotient induced by reduction; not an assertion about every abstract additive-group quotient",
        },
        "cokernel_rows": cokernel_rows,
        "n2_counterexample": {
            "cokernel_order": 5,
            "quotient_coordinate_row_mod5": [1, 2],
            "arithmetic_P_action": "+id",
            "transferred_geometric_action": "-id",
            "arithmetic_fixed_point_count": 5,
            "geometric_fixed_point_count": 1,
        },
        "n6_F4_kernel_sizes": {"periodic": 80, "sign_twisted": 81},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("GRAVITY_ARITHMETIC_RESULTS.json"))
    args = parser.parse_args()
    report = {
        "schema_version": 1,
        "title": "R146 geometry and arithmetic audit of the Qwen gravity cut",
        "inputs": INPUT_REFERENCES,
        "status": "PASS_WITH_INTERPRETATION_CORRECTIONS",
        "geometry": geometry_audit(),
        "arithmetic": arithmetic_audit(),
        "interpretation_corrections": [
            {
                "id": "GA-CURVATURE-SOURCE",
                "verdict": "REFUTED_AS_EXCLUSIVITY_CLAIM",
                "claim": "Curvature must come from R149 defects/seams as the only corpus source.",
                "correction": "The already defined R146 Sol metric has scalar curvature -2/b for every b>0, without adding seams. R149-to-Regge remains a proposed alternative route, not the unique source of geometric curvature.",
            },
            {
                "id": "GA-FLAT-A2",
                "verdict": "CONDITIONAL",
                "claim": "Flat ring products have a2=0.",
                "correction": "For a smooth closed flat torus with the pure scalar Laplacian, R=0 and a2=0. With L=-(nabla^2+E), a2 contains tr(E+R/6); potentials, finite internal operators, boundaries and singular defects need separate treatment. Flatness alone does not force the full a2 to vanish. Zero curvature on one fixed background does not remove an integral-R term from the spectral-action functional when metric variations are allowed.",
            },
            {
                "id": "GA-SPECTRAL-ACTION-SCALE",
                "verdict": "NOTATION_CORRECTION",
                "claim": "S=Tr f(D/Lambda^2) for a first-order Dirac D.",
                "correction": "Use Tr f(D/Lambda), or a function of D^2/Lambda^2. State the chosen cutoff function and operator convention.",
            },
            {
                "id": "GA-PROFINITE-UV",
                "verdict": "OPEN_NOT_NO_GO",
                "claim": "Arithmetic tower gives a profinite non-Riemannian UV object.",
                "correction": "An inverse limit first requires compatible quotient maps. The periodic ideals are ordered by n dividing m; sign-twisted ideals have the simple divisibility map when m/n is odd. Such a profinite limit has no automatic Riemannian metric, physical length scale or UV dynamics. This does not prove an emergent-continuum construction impossible.",
            },
            {
                "id": "GA-GEOMETRY-PHYSICS",
                "verdict": "SCOPE_BOUNDARY",
                "claim": "The Sol isometry/Ricci flow is a physical gravity result.",
                "correction": "It is an exact result in three-dimensional Riemannian geometry. No Lorentzian spacetime, Einstein dynamics, stress tensor or physical clock is constructed here.",
            },
        ],
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"status": report["status"], "output": str(args.output), "scalar_curvature": report["geometry"]["scalar_curvature"]}, ensure_ascii=False))


if __name__ == "__main__":
    main()
