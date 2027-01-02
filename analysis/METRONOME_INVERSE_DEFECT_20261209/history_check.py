"""Recompute the R140 and stationary #253 checks using only Python's standard library.

Run: python history_check.py [path/to/HISTORIES.json]
Without a path, download the pinned vm-lab input and check its SHA-256.
"""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path
from urllib.request import urlopen


HISTORY_URL = (
    "https://raw.githubusercontent.com/IgorSabirov/vm-lab/"
    "fcc006b30e120fb536eba09288deeaf2dc42f167/"
    "analysis/R140_HAAR_SORKIN/HISTORIES.json"
)
HISTORY_SHA256 = "67c8173473211d84e3e68a8bdf5b464bad4bd5a6551c28e2214ba8f7a3dc6f82"


def history_weights(rows):
    """Return the fully recorded and coherently summed integer weights."""
    recorded = 0
    endpoints = {}
    for row in rows:
        for endpoint, real, imag in row["amplitudes"]:
            recorded += real * real + imag * imag
            old_real, old_imag = endpoints.get(endpoint, (0, 0))
            endpoints[endpoint] = (old_real + real, old_imag + imag)
    coherent = sum(real * real + imag * imag for real, imag in endpoints.values())
    return recorded, coherent


def brier_loss(rows, suffix_length, total_weight):
    groups = {}
    for row in rows:
        prefix_suffix = tuple(row["lengths"][7 - suffix_length:7])
        weight, _ = history_weights([row])
        total, success = groups.get(prefix_suffix, (0, 0))
        groups[prefix_suffix] = (total + weight, success + weight * (row["lengths"][7] == 3))
    return sum(
        Fraction(success * (total - success), total_weight * total)
        for total, success in groups.values()
    )


def check_r140(source):
    if sha256(source).hexdigest() != HISTORY_SHA256:
        raise ValueError("History table SHA-256 does not match the pinned vm-lab input")
    data = json.loads(source)
    rows = data["branches"]
    assert len(rows) == 92 and len(data["named_endpoints"]) == 40
    final_three = [row for row in rows if row["lengths"][7] == 3]
    both_three = [row for row in final_three if row["lengths"][6] == 3]
    final_three_other = [row for row in final_three if row["lengths"][6] != 3]
    total_weight, coherent_total = history_weights(rows)
    assert total_weight == coherent_total == 256
    assert history_weights(final_three) == (66, 82)
    assert history_weights(both_three) == (52, 56)
    assert history_weights(final_three_other) == (14, 22)
    print("R140 integer weights (fully recorded, coherent sum):")
    for label, event in [
        ("L8 = 3", final_three),
        ("L8 = 3 and L7 = 3", both_three),
        ("L8 = 3 and L7 != 3", final_three_other),
    ]:
        print(f"  {label:22s} {history_weights(event)} / {total_weight}")
    print("  cross term inside L8 = 3:", Fraction(82 - 56 - 22, total_weight))
    losses = [brier_loss(rows, length, total_weight) for length in range(8)]
    assert losses == [
        Fraction(3135, 16384), Fraction(187, 1728), Fraction(3, 32),
        Fraction(157, 1792), Fraction(109, 1280), Fraction(85, 1024),
        Fraction(5, 64), Fraction(5, 64),
    ]
    for length, loss in enumerate(losses):
        print(f"  suffix {length}: Brier loss {str(loss):>10s} = {float(loss):.12f}")


def check_qhole():
    omega = 0.22331315034227964
    h_squared = 1.0 - omega * omega
    h = math.sqrt(h_squared)
    background = 1.5 / h_squared
    depth_at_interface = background - 1.0
    radius = 3.834300938290658
    scaled_radius = h * radius
    core_amplitude = scaled_radius / math.sinh(scaled_radius)
    assert math.isclose(core_amplitude, 0.17811098955913002, rel_tol=1e-13)
    assert math.isclose(
        1 / math.tanh(scaled_radius) - 1 / scaled_radius,
        depth_at_interface * (1 + 1 / scaled_radius),
        rel_tol=1e-13,
    )
    print(f"#253: h={h:.12f}, f_bg={background:.12f}, f(0)={core_amplitude:.12f}")
    previous_correction = math.inf
    for distance in range(4):
        point = radius + distance / h
        correction = depth_at_interface * radius / point * math.exp(-distance)
        amplitude = background - correction
        assert 0 < correction < previous_correction
        previous_correction = correction
        print(f"  h(r-R)={distance}: r={point:.9f}, f={amplitude:.9f}, "
              f"relative correction={correction / background:.9f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("history_file", nargs="?", type=Path)
    args = parser.parse_args()
    if args.history_file:
        source = args.history_file.read_bytes()
    else:
        with urlopen(HISTORY_URL, timeout=20) as response:
            source = response.read()
    check_r140(source)
    check_qhole()


if __name__ == "__main__":
    main()
