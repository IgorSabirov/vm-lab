#!/usr/bin/env python3
"""Finite exact checks for binary name paths as clopen Z_2 cylinders."""
import itertools
import json


def address(path):
    return sum((bit == "r") << i for i, bit in enumerate(path))


def cylinder(path):
    m = len(path)
    return address(path), m  # a + 2^m Z_2


def prefix(a, b):
    return len(a) <= len(b) and b[:len(a)] == a


def disjoint(path_a, path_b):
    # Two 2-adic cylinders are disjoint iff neither path extends the other.
    return not prefix(path_a, path_b) and not prefix(path_b, path_a)


def complement(path):
    return "".join("r" if c == "l" else "l" for c in path)


def v2(n):
    if n == 0:
        return float("inf")
    return (abs(n) & -abs(n)).bit_length() - 1


def main():
    paths = [""]
    for n in range(1, 7):
        paths.extend("".join(p) for p in itertools.product("lr", repeat=n))

    # Every cylinder splits into two disjoint children whose union is its parent.
    split_checks = 0
    for p in paths:
        parent_a, parent_m = cylinder(p)
        left_a, left_m = cylinder(p + "l")
        right_a, right_m = cylinder(p + "r")
        assert left_m == right_m == parent_m + 1
        assert left_a == parent_a
        assert right_a == parent_a + (1 << parent_m)
        assert disjoint(p + "l", p + "r")
        split_checks += 1

    # Every prefix-free family has pairwise disjoint cylinders.
    antichain_checks = 0
    for n in range(1, 5):
        level = ["".join(p) for p in itertools.product("lr", repeat=n)]
        for p, q in itertools.combinations(level, 2):
            assert disjoint(p, q)
            antichain_checks += 1

    # z -> -1-z is an isometry: differences are exactly negated.
    isometry_checks = 0
    for x in range(64):
        for y in range(64):
            if x == y:
                continue
            assert v2((-1 - x) - (-1 - y)) == v2(x - y)
            isometry_checks += 1

    # Finite n-bit reversal is not uniformly 2-adic continuous as n grows.
    reversal_lower_bounds = {}
    for n in range(2, 9):
        x, y = 0, 1 << (n - 1)
        rx = int(f"{x:0{n}b}"[::-1], 2)
        ry = int(f"{y:0{n}b}"[::-1], 2)
        ratio = (abs(rx - ry) / abs(x - y))
        assert ratio == 1 / (1 << (n - 1))
        # For the 2-adic metric, d(rx,ry)/d(x,y) = 2^(n-1).
        reversal_lower_bounds[str(n)] = 1 << (n - 1)

    result = {
        "status": "PASS",
        "paths_through_depth": 6,
        "cylinder_splits_checked": split_checks,
        "same_level_antichain_pairs_checked": antichain_checks,
        "complement_isometry_pairs_checked": isometry_checks,
        "complement_map": "z -> -1-z",
        "finite_bit_reversal_lipschitz_lower_bounds": reversal_lower_bounds,
        "scope": "Finite cylinder identities and exact integer witnesses; no canonical cyclic-ring basepoint or BT lattice embedding."
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
