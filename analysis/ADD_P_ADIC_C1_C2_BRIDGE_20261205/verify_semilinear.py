#!/usr/bin/env python3
"""Fixed-point spectrum of GammaL(1,16) maps x -> c*x^(2^j)."""
import json

MOD = 0b10011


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


def main():
    histogram = {}
    maps = []
    for c in range(1, 16):
        for j in range(4):
            fixed = [x for x in range(16) if mul(c, power(x, 2**j)) == x]
            histogram[len(fixed)] = histogram.get(len(fixed), 0) + 1
            maps.append({"c": c, "j": j, "fixed_count": len(fixed)})
    histogram = {str(k): histogram[k] for k in sorted(histogram)}
    assert histogram == {"1": 24, "2": 30, "4": 5, "16": 1}
    assert sum(histogram.values()) == 60
    assert 8 not in map(int, histogram)

    result = {
        "status": "PASS",
        "semilinear_maps_checked": 60,
        "fixed_point_histogram": histogram,
        "C1_flip_on_4_labels_fixed_points": 2,
        "trivial_16_label_extension_fixed_points": 8,
        "xor3_fixed_points": 0,
        "conclusion": "No GammaL(1,16) map has 8 fixed points; conjugacy to this semilinear class is impossible for the 16-label flip extension.",
        "scope": "Excludes only the enumerated semilinear class, not arbitrary p-adic representations."
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
