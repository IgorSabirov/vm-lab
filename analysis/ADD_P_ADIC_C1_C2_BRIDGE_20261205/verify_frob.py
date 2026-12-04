#!/usr/bin/env python3
"""Exhaustive F_16 check: psi o rev4 = Frob^2 o psi."""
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


BETA = 8  # x^3
BASIS = (BETA, power(BETA, 2), power(BETA, 8), power(BETA, 4))


def psi(s):
    out = 0
    for i, basis_element in enumerate(BASIS):
        if (s >> i) & 1:
            out ^= basis_element
    return out


def main():
    orbit = [power(BETA, 2**i) for i in range(4)]
    assert orbit == [8, 12, 15, 10]
    assert BASIS == (8, 12, 10, 15)
    table = []
    for s in range(16):
        lhs = psi(rev4(s))
        rhs = power(psi(s), 4)
        assert lhs == rhs, (s, lhs, rhs)
        table.append({"label": s, "rev4": rev4(s), "psi": psi(s), "frobenius2_psi": rhs})
    assert len({psi(s) for s in range(16)}) == 16
    result = {
        "status": "PASS",
        "field": "F2[x]/(x^4+x+1)",
        "modulus_integer": MOD,
        "beta": BETA,
        "frobenius_orbit": orbit,
        "basis_coordinate_order": BASIS,
        "identity": "psi(rev4(s)) = psi(s)^4 for all 16 labels",
        "labels_checked": 16,
        "table": table,
        "interpretation": "Exact F2-linear conjugacy on the label alphabet; field multiplication is transported, not source-intrinsic."
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
