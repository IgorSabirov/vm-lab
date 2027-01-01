"""Supplementary check of the forward author-clarified C1 rule. Python >=3.10."""
import csv
import json
from collections import Counter
from itertools import product
from pathlib import Path


def labelled(word):
    """Within each species a particle is labelled by its initial position."""
    return [(i if s & 1 else None, i if s & 2 else None) for i, s in enumerate(word)]


def step(cells):
    """Parallel interaction, then read a from the right and b from the left."""
    n = len(cells)
    merges = {i for i, (a, b) in enumerate(cells)
              if a is not None and b is None
              and cells[(i + 1) % n][0] is None and cells[(i + 1) % n][1] is not None}
    merged_right = {(i + 1) % n for i in merges}
    expanded = []
    splits = 0
    for i, (a, b) in enumerate(cells):
        if i in merged_right:
            continue
        if i in merges:
            expanded.append((a, cells[(i + 1) % n][1]))
        elif a is not None and b is not None:
            expanded.extend(((a, None), (None, b)))
            splits += 1
        else:
            expanded.append((a, b))
    shifted = [(expanded[(i + 1) % len(expanded)][0], b)
               for i, (_, b) in enumerate(expanded)]
    assert len(shifted) == n + splits - len(merges)
    return shifted, len(merges)


def check_gap(word, counters):
    """Check the exact distance identity for each labelled b,a on a merger-free input."""
    cells = labelled(word)
    after, mergers = step(cells)
    if mergers:
        return
    counters["merger_free_inputs"] += 1
    a_pos = {a: i for i, (a, _) in enumerate(after) if a is not None}
    b_pos = {b: i for i, (_, b) in enumerate(after) if b is not None}
    n = len(word)
    for b in b_pos:
        for a in a_pos:
            distance = (a - b) % n
            if distance == 0:
                expected = len(after) - 2
                counters["coincident_pairs"] += 1
            else:
                interior_splits = sum(word[(b + j) % n] == 3 for j in range(1, distance))
                expected = distance - 1 + interior_splits
                counters["separated_pairs"] += 1
            assert (a_pos[a] - b_pos[b]) % len(after) == expected


def block_check(word, steps):
    cells = labelled(word)
    na = sum(a is not None for a, _ in cells)
    nb = sum(b is not None for _, b in cells)
    sizes = [len(cells)]
    extinction = None
    for t in range(steps):
        cells, merges = step(cells)
        if merges == 0 and extinction is None:
            extinction = t
        if extinction is not None:
            assert merges == 0
        sizes.append(len(cells))
    assert extinction is not None
    if not na or not nb:
        assert len(set(sizes)) == 1
        return na, nb, extinction, 0, 0
    deltas = [sizes[t + sizes[t]] - sizes[t] for t in range(extinction, steps)
              if t + sizes[t] <= steps]
    assert deltas and all(1 <= k <= na * nb for k in deltas)
    return na, nb, extinction, len(deltas), max(deltas)


def exact_two_particle(size, horizon):
    cells = labelled((3,) + (0,) * (size - 1))
    k = 0
    for t in range(horizon + 1):
        event = any(a is not None and b is not None for a, b in cells)
        assert len(cells) == size + k
        predicted = t == k * size + k * (k - 1) // 2
        assert event == predicted
        k += int(event)
        if t < horizon:
            cells, merges = step(cells)
            assert not merges
    return len(cells)


def main():
    root = Path(__file__).resolve().parent
    counts = Counter()
    with (root / "blocks.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["word", "n_a", "n_b", "extinction", "complete_windows", "max_gain"])
        for n in range(1, 8):
            for word in product(range(4), repeat=n):
                counts["all_words"] += 1
                check_gap(word, counts)
                if any(word[i:] + word[:i] < word for i in range(1, n)):
                    continue
                na, nb, m, windows, largest = block_check(word, 64)
                counts["rotation_classes"] += 1
                counts["classes_with_both_types"] += int(na > 0 and nb > 0)
                counts["block_windows"] += windows
                counts["latest_extinction"] = max(counts["latest_extinction"], m)
                writer.writerow(["".join(map(str, word)), na, nb, m, windows, largest])
    results = {"counts": dict(counts), "block_horizon": 64,
               "two_particle_horizon": 20000,
               "two_particle_final_sizes": {str(n): exact_two_particle(n, 20000) for n in (1, 4, 16)}}
    (root / "check.json").write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps(results))


if __name__ == "__main__":
    main()
