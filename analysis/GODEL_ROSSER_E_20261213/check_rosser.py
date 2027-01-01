"""Finite tests for order, insertion and transpositions in Rosser_E.

Labels i denote the *strings* not^i A. Streams are synthetic. No proof
predicate of PA, nonstandard integer or arithmetic model is simulated.
"""
import argparse
import csv
import hashlib
import io
import json
from collections import Counter
from graphlib import TopologicalSorter
from itertools import permutations, product
from math import factorial
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"
N = 8


def check(ok, *context):
    if not ok:
        raise AssertionError(context)


def oriented_order(pattern):
    # A bit 1 asks for i before i+1. A dot places no constraint.
    graph = TopologicalSorter()
    for i in range(len(pattern) + 1):
        graph.add(i)
    for i, sign in enumerate(pattern):
        if sign == "1":
            graph.add(i + 1, i)
        elif sign == "0":
            graph.add(i, i + 1)
    return tuple(graph.static_order())


def exercise_stream(order, k):
    """Conditional test starting at a given switch. No search for H or L."""
    size = len(order)
    # Both positions of an exchange lie beyond the fixed prefix.
    prefix = (-1,) * k
    original = prefix + (-2,) * (size + 1) + tuple(reversed(order)) + order
    inserted = original[:k] + order + original[k:]
    check(inserted[:k] == prefix and inserted[k + size:] == original[k:])
    perm = list(range(len(original)))
    for i, label in enumerate(order):
        p = original.index(label)
        check(p > k + size)
        perm[k + i], perm[p] = p, k + i
    check(perm[:k] == list(range(k)))
    check(all(perm[perm[i]] == i for i in range(len(perm))))
    permuted = tuple(original[i] for i in perm)
    check(Counter(original) == Counter(permuted))
    for stream in (inserted, permuted):
        check(all(stream.index(x) == k + i for i, x in enumerate(order)))
    return "".join("1" if permuted.index(i) < permuted.index(i + 1) else "0"
                   for i in range(size - 1))


def brute_counts():
    # Independent check by enumerating ranks, without sorting a graph.
    hist = Counter()
    for rank in permutations(range(N + 1)):
        bits = "".join("1" if rank[i] < rank[i + 1] else "0" for i in range(N))
        hist[bits] += 1
    check(len(hist) == 2**N and sum(hist.values()) == factorial(N + 1))
    partial = Counter()
    for bits, count in hist.items():
        for mask in range(2**N):
            key = "".join(b if (mask >> i) & 1 else "." for i, b in enumerate(bits))
            partial[key] += count
    return partial


def generate():
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["constraints", "witness_order", "full_answers", "order_count"])
    counts = brute_counts()
    check(len(counts) == 3**N)
    totals = [0] * (N + 1)
    for j, pattern in enumerate(map("".join, product(".01", repeat=N))):
        order = oriented_order(pattern)
        answers = exercise_stream(order, j % 5)
        check(all(c == "." or c == bit for c, bit in zip(pattern, answers)), pattern)
        check(counts[pattern] > 0, pattern)
        totals[N - pattern.count(".")] += 1
        writer.writerow([pattern, " ".join(map(str, order)), answers, counts[pattern]])
    check(counts["." * N] == factorial(N + 1))
    check(counts["0" * N] == counts["1" * N] == 1)
    check(sum(counts.values()) == 2**N * factorial(N + 1))
    # Direct E example and all 24 orders on A, not A, not not A, not^3 A.
    witness = (0, 3, 2, 1)
    check(exercise_stream(witness, 3)[::2] == "10")
    pairs = Counter(exercise_stream(order, 2)[::2] for order in permutations(range(4)))
    check(pairs == {"00": 6, "01": 6, "10": 6, "11": 6})
    csv_bytes = out.getvalue().encode("ascii")
    result = {
        "case": "synthetic order constraints on strings not^i A",
        "edges": N, "partial_patterns": len(counts), "full_patterns": 2**N,
        "by_constrained_edges": totals, "rank_permutations": factorial(N + 1),
        "orders_per_answer_pair_A_notnotA": dict(pairs),
        "example_order": list(witness), "example_answers_A_notnotA": "10",
        "differences_between_insertion_and_swaps_in_first_positions": 0,
        "csv_sha256": hashlib.sha256(csv_bytes).hexdigest(),
    }
    return {"orders.csv": csv_bytes, "rosser.json": (
            json.dumps(result, sort_keys=True, indent=2) + "\n").encode("ascii")}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-to", type=Path, help="create outputs in a new directory")
    opt = parser.parse_args()
    outputs = generate()
    if opt.write_to:
        opt.write_to.mkdir(parents=True, exist_ok=False)
    for name, data in outputs.items():
        if opt.write_to:
            (opt.write_to / name).write_bytes(data)
        else:
            check((DATA / name).read_bytes() == data, name, "byte mismatch")
        print(name, hashlib.sha256(data).hexdigest(), "OK")


if __name__ == "__main__":
    main()
