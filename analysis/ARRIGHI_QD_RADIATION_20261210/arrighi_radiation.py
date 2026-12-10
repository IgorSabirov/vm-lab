"""Radiation on the two R131 rings. Python 3.10+, no dependencies for the standalone run.

python arrighi_radiation.py
python arrighi_radiation.py --compare-tov /path/to/ToV

The optional check uses the project environment (NumPy and SciPy).
ToV revision 3a22e3f9afbafb4b6c66b5378e8f5acc85cb5d25
R130 QI: experiments/EXP-r130-crosscheck/r130_reference.py
QD: Fig. 15 and Theorem 5 of arXiv:2306.07121v2 and experiments/EXP-add-contact-law/check.py
Labels are a1 + 2*b1 + 4*a2 + 8*b2. Only cyclic words and counts are observed.
The outputs have no physical units. There is no escape, cooling or cosmological matching step.
"""

import argparse
from itertools import product
import json
from pathlib import Path
import runpy


WORDS = {"A": "111111221212222222112121", "B": "111112111121222221222212"}


def transport(w):
    return tuple((s & 10) | (w[(i+1) % len(w)] & 5) for i, s in enumerate(w))


def merge_split(w):
    # Scan from a vertex that is not the right endpoint of a merge across the cut.
    merges = {(1, 2): 3, (8, 4): 12}
    splits = {v: k for k, v in merges.items()}
    if (w[-1], w[0]) in merges:
        w = w[-1:] + w[:-1]
    out = []
    i = 0
    while i < len(w):
        pair = w[i:i+2]
        if pair in merges:
            out.append(merges[pair])
            i += 2
        else:
            out.extend(splits.get(w[i], (w[i],)))
            i += 1
    return tuple(out)


def mirror(s):
    return ((s & 5) << 1) | ((s & 10) >> 1)


def collision_tables():
    right = {}
    for z in (0, 1):
        cycle = (2+8*z, 1+4*z, 9+4*z, 6+8*z)
        right.update(zip(cycle, cycle[1:]+cycle[:1]))
    left = {mirror(k): mirror(v) for k, v in right.items()}
    return ((right, -1), (left, 1))


COLLISIONS = collision_tables()


def collide(w):
    for table, offset in COLLISIONS:
        w = tuple(table.get(s, s) if w[(i+offset) % len(w)] & 3 == 3 else s
                  for i, s in enumerate(w))
    return w


def counts(w):
    return tuple(sum(bool(s & bit) for s in w) for bit in (1, 2, 4, 8))


def clump(w):
    return sum(int(bool(s & 1)) * ((w[(i+1) % len(w)] & 3) == 3)
               + int(bool(s & 2)) * ((w[(i-1) % len(w)] & 3) == 3)
               for i, s in enumerate(w))


def cyclic(w):
    return min(w[i:]+w[:i] for i in range(len(w)))


def exhaustive():
    total = qd_changes = 0
    for length in (2, 3, 4):
        for w in product(range(16), repeat=length):
            c = counts(w)
            assert counts(transport(merge_split(w))) == c
            dest = transport(collide(w))
            nr = sum(c[2:])
            nr1 = sum(counts(dest)[2:])
            assert clump(w)-nr == clump(dest)-nr1
            total += 1
            qd_changes += nr != nr1
    return dict(total=total, QI_charge_violations=0, QD_invariant_violations=0,
                QD_radiation_number_changes=qd_changes)


def histories(source, reference):
    result = {}
    for label, interaction in (("QI", merge_split), ("QD", collide)):
        word = source
        rows = []
        for step in range(25):
            occ = counts(word)
            rows.append(dict(step=step, vertices=len(word), ports=occ, radiation=sum(occ[2:]),
                             clump=clump(word)))
            if step == 24:
                break
            nxt = transport(interaction(word))
            if reference:
                native = reference["R"]
                if label == "QI":
                    project = native["forward"](native["named"](word), (1, -1))
                else:
                    project = native["transport"](native["named"](reference["collision"](word)), 2)
                assert cyclic(nxt) == cyclic(native["word"](project))
            word = nxt
        result[label] = rows
    assert all(r["radiation"] == 0 for r in result["QI"])
    assert all(r["radiation"] == r["clump"] for r in result["QD"])
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare-tov", type=Path)
    args = parser.parse_args()
    ref = None
    if args.compare_tov:
        ref = runpy.run_path(str(args.compare_tov / "experiments/EXP-add-contact-law/check.py"))
    data = {key: histories(tuple(map(int, s)), ref) for key, s in WORDS.items()}
    assert [(data["A"]["QD"][t]["radiation"], data["B"]["QD"][t]["radiation"]) for t in (4, 9)] == [(8, 6), (6, 8)]
    print(json.dumps(dict(words=WORDS, exhaustive=exhaustive(), trajectories=data,
                          ToV_cyclic_output_crosschecked=ref is not None,
                          scope="Closed rings; internal occupation counts. No energy, volume or escape calibration."),
                     indent=2))
