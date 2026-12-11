"""Exact R=107/109 random-clock generator driving the two Q cycles.

Run: python q_rng_joint.py   (Python 3.10+ and SymPy).
No random sampling. This coupling is a new model: lane zero of the 104-bit
word drives one half-step of Q. Read the lane BEFORE shifting both registers.
Independent, fair controls decide one or two shifts of each register.
Sources: Stipcevic, arXiv:2612.10831 (Table 1, Table 2 and Eq. 11).
"""
from collections import Counter
from fractions import Fraction
from itertools import product

from q_ensemble import at_time
from rng_infinite_paths import PAIRS, Register, check_short_periods, check_observation_rank

A, B = (Register(*spec) for spec in PAIRS[104])
RINGS = ((0b0110, 0b0001), (0b0110, 0b0111))
CONTROLS = tuple(product((0, 1), repeat=2))
D = A.mask * B.mask


def left(ring):
    return f"{ring[0]:04b}"


def transition(state, control):
    """One column of a conditional permutation, evaluated at a single state."""
    a, b, ring = state
    u, v = control
    lane = (a ^ (b >> 103)) & 1
    ring = at_time(ring, lane, pairs=2)
    a, b = A.shift(a), B.shift(b)
    if u:
        a = A.shift(a)
    if v:
        b = B.shift(b)
    return a, b, ring


def propagate(mu):
    """Apply the complete transition operator without constructing a 4D-square matrix."""
    result = Counter()
    for state, weight in mu.items():
        for control in CONTROLS:
            result[transition(state, control)] += Fraction(weight) / 4
    return result


def left_distribution(mu):
    result = Counter()
    for (_, _, ring), weight in mu.items():
        result[left(ring)] += weight
    return dict(sorted(result.items()))


def verify_mixing():
    # On the two individual nonzero register orbits, all states communicate:
    # after n steps each can advance by any count between n and 2n, independently.
    check_short_periods(A, B)
    # Two paths of equal length connect the same register states but flip
    # ring phase relative to each other. Irreducibility and aperiodicity of
    # the joint evolution within each sector follow by visiting this fork and
    # then continuing to any target register state at any sufficiently late time.
    for ring in RINGS:
        start = (1 << 106, 1, ring)
        first = transition(transition(start, (0, 0)), (1, 0))
        second = transition(transition(start, (1, 0)), (0, 0))
        assert first[:2] == second[:2]
        assert first[2] != second[2] and first[2] == at_time(second[2], 1, 2)
    # Each conditional transition permutes the nonzero register states. Once
    # their old values are recovered, Q^lane is also invertible. Therefore
    # the exact stationary measure is uniform within each of the two sectors.


def stationary_lane_pair():
    # For either possible internal shift count the two readout rows have rank 2.
    # Each 2-bit string thus has 2^(m-2) preimages before deleting the zero state.
    # Convolve both corrected histograms under XOR and divide by D.
    check_observation_rank(A, 0, 2)
    check_observation_rank(B, 103, 2)
    counts_a = [(1 << (A.size - 2)) - int(x == 0) for x in range(4)]
    counts_b = [(1 << (B.size - 2)) - int(x == 0) for x in range(4)]
    return {x: Fraction(sum(n * counts_b[x ^ i] for i, n in enumerate(counts_a)), D)
            for x in range(4)}


def stationary_triples():
    # Under stationary product measure, starting sector and phase are independent
    # of the registers. The first two lane bits decide all three visible labels.
    triples = Counter()
    pairs = stationary_lane_pair()
    for ring in RINGS:
        for phase in (0, 1):
            x = at_time(ring, phase, 2)
            for bits, p in pairs.items():
                y = at_time(x, bits >> 1, 2)
                z = at_time(y, bits & 1, 2)
                triples[left(x), left(y), left(z)] += p / 4
    assert sum(triples.values()) == 1
    return triples


def next_given(triples, previous, current, target):
    denominator = sum(p for (x, y, _), p in triples.items() if (x, y) == (previous, current))
    return triples.get((previous, current, target), 0) / denominator


def main():
    verify_mixing()
    # Choose explicit nonzero register seeds; no random initialization or burn-in.
    mu = {(1 << 106, 1, ring): Fraction(1, 2) for ring in RINGS}
    for t in range(5):
        print("t =", t, left_distribution(mu))
        assert sum(mu.values()) == 1
        mu = propagate(mu)
    triples = stationary_triples()
    visible = Counter()
    for (x, _, _), p in triples.items():
        visible[x] += p
    assert visible == {"0110": Fraction(1, 2), "0011": Fraction(1, 4), "0111": Fraction(1, 4)}
    print("Stationary readout:", dict(visible))
    for ring in RINGS:
        phases = Counter(left(at_time(ring, j, 2)) for j in (0, 1))
        print("One trajectory in sector", ring, {s: Fraction(n, 2) for s, n in phases.items()})
    for x, expected in (("0011", 0), ("0111", Fraction(1, 2))):
        p = next_given(triples, x, "0110", "0111")
        assert p == expected
        print(f"P(next=0111 | previous={x}, current=0110) = {p}")


if __name__ == "__main__":
    main()
