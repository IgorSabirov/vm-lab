"""Random-clock Galois pairs and exact infinite-time bit statistics (Python 3.10+).

Independent implementation of arXiv:2612.10831v1, Eqs. 7, 8, 11 and Table 2
(two-control mode). In the mathematical model each register receives a fresh
independent fair bit at every clock. Simulations use OS bytes by default, or
the user's raw binary control file, read MSB first. No QRNG data are bundled.

    python rng_infinite_paths.py
    python rng_infinite_paths.py --width 800 --sample 32 --bits-file controls.bin
    python rng_infinite_paths.py --bh1-csv /path/to/bh1_sequence/results/.../H.csv

--sample prints one lane on consecutive clocks after the paper's warm-up.
The exact limit reported by default is for the 104-bit configuration.
"""
import argparse
import csv
import os
from collections import Counter
from fractions import Fraction
from itertools import count, islice, product
from math import comb, gcd, isqrt

# width: (length, locations of feedback taps) for each register
PAIRS = {
    104: ((107, (0, 2, 63, 65)), (109, (0, 1, 6, 7))),
    800: ((809, (0, 136, 270, 406, 542, 677)), (811, (0, 133, 269, 401, 538, 675))),
}
RINGS = {"A": "111111221212222222112121", "B": "111112111121222221222212"}


class Register:
    def __init__(self, size, taps):
        self.size = size
        self.mask = (1 << size) - 1
        self.feedback = sum(1 << i for i in taps)

    def shift(self, state):
        overflow = state >> (self.size - 1)
        return ((state << 1) & self.mask) ^ (self.feedback if overflow else 0)

    def multiply(self, a, b):
        """GF(2) polynomial product modulo the feedback polynomial."""
        value = 0
        while b:
            if b & 1:
                value ^= a
            b >>= 1
            a = self.shift(a)
        return value

    def x_power(self, n):
        """State after n shifts from 1, by binary exponentiation."""
        if n < 0:
            raise ValueError("negative exponent")
        value, base = 1, 2
        while n:
            if n & 1:
                value = self.multiply(value, base)
            base = self.multiply(base, base)
            n >>= 1
        return value

    def pullback(self, row):
        """Apply transpose of the one-step transition to an observation mask."""
        feedback_bit = (self.feedback & row).bit_count() % 2
        return (row >> 1) | (feedback_bit << (self.size - 1))


def bits_from_bytes(reader):
    """Use os.urandom or an open binary file's read method. Stop at EOF."""
    while chunk := reader(256):
        for byte in chunk:
            for shift in range(7, -1, -1):
                yield (byte >> shift) & 1


def words(width, controls, warmup=0):
    """Stream output words; each transition consumes exactly two control bits.

    The all-ones state is observation zero. The returned first observation
    follows warmup transitions. An incomplete final control pair is ignored.
    """
    reg_a, reg_b = (Register(*spec) for spec in PAIRS[width])
    a, b = reg_a.mask, reg_b.mask
    mask = (1 << width) - 1
    controls = iter(controls)
    if warmup < 0:
        raise ValueError("negative warm-up")
    for t in count():
        if t >= warmup:
            reverse_b = int(format(b & mask, f"0{width}b")[::-1], 2)
            yield (a & mask) ^ reverse_b
        ra, rb = next(controls, None), next(controls, None)
        if rb is None:
            return
        a, b = reg_a.shift(a), reg_b.shift(b)
        if ra:
            a = reg_a.shift(a)
        if rb:
            b = reg_b.shift(b)


def endpoint_weight(t, extra_a, extra_b):
    """Probability of the two unwrapped shift counts t+extra_a, t+extra_b."""
    if t < 0:
        raise ValueError("negative time")
    if not (0 <= extra_a <= t and 0 <= extra_b <= t):
        return Fraction(0)
    return Fraction(comb(t, extra_a) * comb(t, extra_b), 4**t)


def prime_by_trial(n):
    return n == 2 or (n >= 3 and n % 2 == 1 and
                      all(n % d for d in range(3, isqrt(n) + 1, 2)))


def pocklington_step(n, q, witness):
    """Given prime q, certify n using a factor q > sqrt(n) of n-1."""
    return ((n - 1) % q == 0 and q*q > n and pow(witness, n-1, n) == 1
            and gcd(pow(witness, (n-1)//q, n) - 1, n) == 1)


def check_short_periods(a, b):
    da, db = a.mask, b.mask
    # Lucas-Lehmer certificate for prime M_107.
    assert prime_by_trial(107)
    u = 4
    for _ in range(107 - 2):
        u = (u*u - 2) % da
    assert u == 0
    # Complete factorization of M_109; the two large primality certificates
    # reduce to a small enough integer for deterministic trial division.
    small, large = 745988807, 870035986098720987332873
    middle, base = 16910977804748891839, 11791342130483
    assert small * large == db and prime_by_trial(small) and prime_by_trial(base)
    assert pocklington_step(middle, base, 2) and pocklington_step(large, middle, 3)
    for reg, factors in ((a, (da,)), (b, (small, large))):
        assert reg.x_power(reg.mask) == 1
        assert all(reg.x_power(reg.mask // q) != 1 for q in factors)


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            pivot = row.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
    return len(basis)


def check_observation_rank(reg, lane, length):
    for gaps in product((1, 2), repeat=length-1):
        row = 1 << lane
        rows = [row]
        for gap in gaps:
            for _ in range(gap):
                row = reg.pullback(row)
            rows.append(row)
        assert rank(rows) == length


def four_bit_limit():
    """Consecutive reads of output lane 0, at equilibrium of the short pair."""
    a, b = (Register(*spec) for spec in PAIRS[104])
    check_short_periods(a, b)
    check_observation_rank(a, 0, 4)
    check_observation_rank(b, 103, 4)
    # For each rank-4 observation, each four-bit pattern has 2^(m-4)
    # preimages in an m-register; removing state 0 removes one zero pattern.
    total = a.mask * b.mask
    other = Fraction(total - 1, 16 * total)
    return {format(w, "04b"): other + (Fraction(1, total) if w == 0 else 0)
            for w in range(16)}


def bh1(csv_path=None):
    target = "1010"
    histograms = {}
    for name, ring in RINGS.items():
        histograms[name] = Counter((ring * 2)[i:i+4] for i in range(len(ring)))
    for name, counts in histograms.items():
        shared = Fraction(counts["2121"] + counts["1212"], 2 * sum(counts.values()))
        print(f"R131 {name}: shared phase {shared}, fresh phase each read 1/16")
    if csv_path is None:
        return
    kernels = {}
    with open(csv_path, newline="") as f:
        for r in csv.DictReader(f):
            key = (r["readout"], r["input"], r["output"])
            if key in kernels:
                raise ValueError(f"duplicate row: {key}")
            kernels[key] = Fraction(int(r["count"]), int(r["denominator"]))
    for name, counts in histograms.items():
        for readout, event in (("one_period", target), ("final_settled", "0001")):
            p = sum(n*kernels[readout, s, event] for s, n in counts.items()) / sum(counts.values())
            print(f"R131 {name}: {readout} {event} {p}")


def main():
    cli = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    cli.add_argument("--width", choices=PAIRS, type=int, default=104, help="for sampled words")
    cli.add_argument("--sample", type=int, default=0, metavar="N", help="sample N clock observations of lane 0")
    cli.add_argument("--bits-file", help="raw binary control data, MSB first; default is OS randomness")
    cli.add_argument("--bh1-csv", help="original measurement table H.csv")
    args = cli.parse_args()
    if args.sample < 0:
        cli.error("sample length must be nonnegative")
    distribution = four_bit_limit()
    assert sum(distribution.values()) == 1
    print("104-bit configuration, lane 0: P_infinity(1010) =", distribution["1010"])
    print("1/16 - P_infinity(1010) =", float(Fraction(1, 16) - distribution["1010"]))
    bh1(args.bh1_csv)
    if args.sample:
        warmup = {104: 2180, 800: 16220}[args.width]
        def sample(reader):
            stream = words(args.width, bits_from_bytes(reader), warmup)
            return "".join(str(word & 1) for word in islice(stream, args.sample))
        if args.bits_file:
            with open(args.bits_file, "rb") as f:
                prefix = sample(f.read)
        else:
            prefix = sample(os.urandom)
        if len(prefix) < args.sample:
            cli.error("control file ended before the requested prefix was complete")
        print("lane 0:", prefix)


if __name__ == "__main__":
    main()
