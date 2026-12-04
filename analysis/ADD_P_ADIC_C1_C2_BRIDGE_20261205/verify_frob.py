#!/usr/bin/env python3
"""Exhaustive F_16 check: psi o rev4 = Frob^2 o psi; enumerate normal bases."""
import itertools
import json

MOD = 0b10011  # x^4 + x + 1


def mul(a, b):
    out = 0
    while b:
        if b & 1:
            out ^= a
        b >>= 1
        a <<= 1
        if a & 0b10000:
            a ^= MOD
    return out


def power(a, n):
    out = 1
    while n:
        if n & 1:
            out = mul(out, a)
        a = mul(a, a)
        n >>= 1
    return out


def rev4(s):
    return (((s >> 0) & 1) << 3) | (((s >> 1) & 1) << 2) | (((s >> 2) & 1) << 1) | ((s >> 3) & 1)


def rank4(values):
    rows = list(values)
    rank = 0
    for bit in range(4):
        pivot = next((i for i in range(rank, len(rows)) if (rows[i] >> bit) & 1), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for i in range(len(rows)):
            if i != rank and ((rows[i] >> bit) & 1):
                rows[i] ^= rows[rank]
        rank += 1
    return rank


def psi_for_basis(s, basis):
    out = 0
    for i, element in enumerate(basis):
        if (s >> i) & 1:
            out ^= element
    return out


def main():
    beta = 8  # x^3; normal, but not primitive (multiplicative order 5)
    orbit = [power(beta, 2**i) for i in range(4)]
    basis = (orbit[0], orbit[1], orbit[3], orbit[2])
    assert orbit == [8, 12, 15, 10]
    assert basis == (8, 12, 10, 15)
    assert power(beta, 5) == 1 and all(power(beta, k) != 1 for k in range(1, 5))

    table = []
    for s in range(16):
        lhs = psi_for_basis(rev4(s), basis)
        rhs = power(psi_for_basis(s, basis), 4)
        assert lhs == rhs, (s, lhs, rhs)
        table.append({"label": s, "rev4": rev4(s), "psi": psi_for_basis(s, basis), "frobenius2_psi": rhs})
    assert len({psi_for_basis(s, basis) for s in range(16)}) == 16

    normal_data = []
    for gamma in range(1, 16):
        gamma_orbit = [power(gamma, 2**i) for i in range(4)]
        if rank4(gamma_orbit) != 4:
            continue
        compatible = []
        for permutation in itertools.permutations(range(4)):
            candidate = tuple(gamma_orbit[i] for i in permutation)
            if all(psi_for_basis(rev4(s), candidate) == power(psi_for_basis(s, candidate), 4)
                   for s in range(16)):
                compatible.append(list(permutation))
        normal_data.append({
            "normal_element": gamma,
            "frobenius_orbit": gamma_orbit,
            "compatible_coordinate_permutations": compatible,
            "compatible_count": len(compatible)
        })

    assert len(normal_data) == 8
    assert all(row["compatible_count"] == 8 for row in normal_data)
    result = {
        "status": "PASS",
        "field": "F2[x]/(x^4+x+1)",
        "modulus_integer": MOD,
        "beta": beta,
        "beta_multiplicative_order": 5,
        "frobenius_orbit": orbit,
        "basis_coordinate_order": basis,
        "identity": "psi(rev4(s)) = psi(s)^4 for all 16 labels",
        "labels_checked": 16,
        "normal_elements": normal_data,
        "normal_element_count": len(normal_data),
        "compatible_permutations_per_normal_element": 8,
        "total_normal_basis_coordinate_identifications": 64,
        "table": table,
        "interpretation": "Exact F2-linear conjugacy on the label alphabet; field multiplication is transported, not source-intrinsic."
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
