"""QD on a finite interval in vacuum, with absorbing boundaries for both species.

Run: python arrighi_open_escape.py > results.json
Optional independent vacuum check: --reference /path/to/annni_cosmo/arrighi_radiation.py

Initial sites have x=0,...,23. Q moves a bits by -1/2 and b bits by +1/2.
The two endpoints are fixed in that frame. Every lane moving outside is removed.
One unit of escaped energy is one radiation bit with unspecified common energy.
Bulk rule: Arrighi, Dowek and Durbec, arXiv:2306.07121v2, Fig. 15.
"""
import argparse
from collections import Counter
import json
from pathlib import Path
import runpy


WORDS = {"A": "111111221212222222112121", "B": "111112111121222221222212"}


def mirror(label):
    return ((label & 5) << 1) | ((label & 10) >> 1)


def tables():
    right = list(range(16))
    for cycle in [(2, 1, 9, 6), (10, 5, 13, 14)]:
        for before, after in zip(cycle, cycle[1:] + cycle[:1]):
            right[before] = after
    left = [mirror(right[mirror(i)]) for i in range(16)]
    return right, left


RIGHT, LEFT = tables()


def rad(word):
    return sum((s >> 2).bit_count() for s in word)


def matter(word):
    return sum((s & 3).bit_count() for s in word)


def collide(word):
    created = absorbed = 0
    for table, neighbors in ((RIGHT, "previous"), (LEFT, "next")):
        control = (0,) + word[:-1] if neighbors == "previous" else word[1:] + (0,)
        out = tuple(table[s] if neighbor & 3 == 3 else s for s, neighbor in zip(word, control))
        for a, b in zip(word, out):
            delta = (b >> 2).bit_count() - (a >> 2).bit_count()
            created += max(delta, 0)
            absorbed += max(-delta, 0)
        word = out
    return word, created, absorbed


def step(word, on_integer_sites):
    post, created, absorbed = collide(word)
    left, right = 0, 0
    if on_integer_sites:
        left, right = post[0] & 5, post[-1] & 10
    else:
        post = (0,) + post + (0,)
    out = tuple((a & 10) | (b & 5) for a, b in zip(post, post[1:]))
    assert matter(word) == matter(out) + matter((left, right))
    assert rad(word) + created == rad(out) + absorbed + rad((left, right))
    return out, created, absorbed, left, right


def simulate(word):
    initial_length = len(word)
    t = emitted = absorbed = lost_matter = 0
    left_steps, right_steps = [], []
    states = [word]
    first_seen = {}
    while word not in first_seen:
        first_seen[word] = t
        word, born, lost, left, right = step(word, len(word) == initial_length)
        t += 1
        if left & 4:
            left_steps.append(t)
        if right & 8:
            right_steps.append(t)
        emitted += born
        absorbed += lost
        lost_matter += matter((left, right))
        states.append(word)
    cycle_start = first_seen[word]
    last = max(left_steps + right_steps, default=0)
    if last > cycle_start:
        raise RuntimeError("The repeated orbit emits; the all-time yield is unbounded.")
    escaped = len(left_steps) + len(right_steps)
    assert escaped == emitted - absorbed - rad(word)
    return dict(escaped=escaped, left_steps=left_steps, right_steps=right_steps,
                last_escape=last, cycle_start=cycle_start, period=t-cycle_start,
                created_through_first_repeat=emitted, absorbed_through_first_repeat=absorbed,
                radiation_at_repeat=rad(word), matter_escaped=lost_matter), states


def check_padded_ring(ref, initial, states, expected):
    # The periodic reference keeps escaped particles in the exterior vacuum.
    # Padding exceeds the light cone. Co-moving ring index i has physical 2*x = 2*(i-pad)+t.
    pad = len(states) + 2
    ring = (0,) * pad + initial + (0,) * pad
    left_steps, right_steps = [], []
    for t, state in enumerate(states):
        offset = pad - t//2
        assert ring[offset:offset+len(state)] == state
        if t + 1 == len(states):
            break
        post = ref["collide"](ring)
        if t % 2 == 0:
            if post[offset] & 4:
                left_steps.append(t+1)
            if post[offset+len(state)-1] & 8:
                right_steps.append(t+1)
        ring = ref["transport"](post)
    assert (left_steps, right_steps) == (expected["left_steps"], expected["right_steps"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path)
    args = parser.parse_args()
    ref = runpy.run_path(str(args.reference)) if args.reference else None
    runs = {}
    for name, string in WORDS.items():
        original = tuple(map(int, string))
        rows = []
        for cut in range(len(original)):
            initial = original[cut:] + original[:cut]
            result, states = simulate(initial)
            if ref is not None:
                check_padded_ring(ref, initial, states, result)
            rows.append(dict(first_site=cut, **result))
        runs[name] = rows
    totals = {key:sum(r["escaped"] for r in rows) for key, rows in runs.items()}
    differences = Counter(a["escaped"]-b["escaped"] for a, b in zip(runs["A"], runs["B"]))
    print(json.dumps(dict(words=WORDS, boundaries="both species freely leave; zero incident flux",
                          initial_positions="integer sites 0..23; Q velocities -1/2 and +1/2 per step",
                          energy_unit="one radiation bit; common unknown energy",
                          end_condition="first repeat of complete site labels and grid phase (length)",
                          number_of_cuts=24, total_over_cuts=totals, cutwise_difference_counts=differences,
                          checked_against_vacuum_padded_periodic_QD=ref is not None, runs=runs), indent=2))


if __name__ == "__main__":
    main()
