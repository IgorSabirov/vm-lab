"""Reproduce or verify the published exact results. No random sampling."""
import argparse
import json
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path

from q_ensemble import Ensemble, at_time
from q_rng_joint import RINGS, left, left_distribution, next_given, propagate, stationary_triples, verify_mixing
from rng_infinite_paths import four_bit_limit
from sympy import Rational

FILE = Path(__file__).with_name("results.json")


def direct_step(ring):
    """Independent two-bit cell update, indexed by current destination cell."""
    return tuple((w & 2) | (ring[(i + 1) % len(ring)] & 1) for i, w in enumerate(ring))


def check_fixed_rings():
    checked = 0
    for length in range(1, 5):
        for initial in product(range(4), repeat=length):
            ring = initial
            for t in range(length + 1):
                assert ring == at_time(initial, t, pairs=1)
                ring = direct_step(ring)
            assert at_time(initial, length, 1) == initial
            checked += 1
    return checked


def prefix_records(word, width):
    if width <= 0 or any(x not in "01" for x in word):
        raise ValueError("expected binary input and a positive frame width")
    return [{"prefix": word[:i], "bit_count": i, "one_bits": word[:i].count("1"),
             "complete_frames": i // width} for i in range(len(word) + 1)]


def encode(distribution):
    return {key: str(weight) for key, weight in sorted(distribution.items())}


def results():
    e = Ensemble({r: Rational(1, 2) for r in RINGS}, pairs=2)
    fixed = {
        "states": [[f"{w:04b}" for w in ring] for ring in e.states],
        "K_columns_are_sources": [[int(v) for v in row] for row in e.K.tolist()],
        "mu0": [str(p) for p in e.mu],
        "even": encode(e.observe(e.after(0), left)),
        "odd": encode(e.observe(e.after(1), left)),
        "time_average": encode(e.observe(e.time_average(), left)),
        "two_bit_rings_checked": check_fixed_rings(),
    }
    assert fixed["two_bit_rings_checked"] == 340
    verify_mixing()
    lane = four_bit_limit()
    assert sum(lane.values()) == 1
    mu = {(1 << 106, 1, ring): Fraction(1, 2) for ring in RINGS}
    first_steps = []
    for t in range(5):
        assert sum(mu.values()) == 1
        first_steps.append({"t": t, "left": encode(left_distribution(mu))})
        if t < 4:
            mu = propagate(mu)
    triples = stationary_triples()
    visible = Counter()
    for (x, _, _), p in triples.items():
        visible[x] += p
    sectors = []
    for ring in RINGS:
        cycle = [at_time(ring, i, 2) for i in range(2)]
        sectors.append(encode({left(state): Fraction(1, 2) for state in cycle}))
    conditional = {x: str(next_given(triples, x, "0110", "0111")) for x in ("0011", "0111")}
    assert conditional == {"0011": "0", "0111": "1/2"}
    word = left(RINGS[0])
    assert left(RINGS[1]) == word
    return {
        "fixed_Q": fixed,
        "generator_lane_zero_stationary_four_reads": encode(lane),
        "joint": {
            "seed_a": str(1 << 106), "seed_b": "1", "initial_sector_weights": ["1/2", "1/2"],
            "first_steps": first_steps, "stationary_left": encode(visible),
            "one_trajectory_by_initial_ring": sectors,
            "stationary_triples": {" ".join(w): str(triples.get(w, 0)) for w in product(sorted(visible), repeat=3)},
            "next_0111_given_previous_and_current_0110": conditional,
        },
        "record": {"width": 4, "prefixes": prefix_records(word, 4)},
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true", help="regenerate results.json")
    args = cli.parse_args()
    report = json.dumps(results(), indent=2, ensure_ascii=False) + "\n"
    if args.write:
        FILE.write_text(report, encoding="utf-8")
    elif report != FILE.read_text(encoding="utf-8"):
        cli.exit(1, "Published results differ from the reproduced data.\n")
    else:
        print("OK: all published exact results match.")
