"""Compare native ToV R130/R135 with an ANNNI response on the same material words.

Run: python check_arrighi_annni.py /path/to/ToV
Tested with ToV commit 3a22e3f9afbafb4b6c66b5378e8f5acc85cb5d25.
"""
import argparse
from collections import Counter
from itertools import product
import json
from pathlib import Path
import runpy
import sys

K_NUM, DEN = 26, 25
CONTROL = ("1122221211111122111121222222", "2111221211111112221121222222")


def numerator(s, periodic):
    size = len(s)
    def zz(d):
        return sum(s[i]*s[(i+d) % size] for i in range(size if periodic else size-d))
    return -DEN*zz(1) + K_NUM*zz(2)


def spectral_readout(word):
    s = [1 if v == 1 else -1 for v in word]
    size = len(s)
    initial = numerator(s, True)
    gaps = []
    for i in range(size):
        flipped = s.copy()
        flipped[i] *= -1
        gaps.append(numerator(flipped, True) - initial)
    def corr(*offsets):
        from math import prod
        return sum(prod(s[(i+d) % size] for d in offsets) for i in range(size))
    c2, c4, four = corr(0, 2), corr(0, 4), corr(-2, -1, 1, 2)
    assert size-c2-c4+four == 4*gaps.count(0)
    return dict(E0=initial/DEN, C2=c2, C4=c4, four_skipping_center=four,
                zero_frequency_weight=gaps.count(0), resonant_sites=[i for i,x in enumerate(gaps) if x==0],
                gap_histogram_in_units_of_J1_over_25=dict(sorted(Counter(gaps).items())))


def analyze_word(string, add, native):
    w = tuple(map(int, string))
    states = [native["named"](w)]
    for _ in range(2):
        states.append(native["forward"](states[-1], (1,-1)))
    assert all(native["equal"](native["backward"](t, (1,-1)), s) for s,t in zip(states,states[1:]))
    from projection_contracts import r135_cyclic_word_observables
    obs = r135_cyclic_word_observables(w)
    assert obs["L2"] == len(states[-1])
    return dict(word=string, add_lengths=[len(s) for s in states],
                HX_in_units_hX_at_J_equal_hX=add["energy"](w),
                r135=obs, annni=spectral_readout(w))


def matched_pair(strings, add, native):
    from projection_contracts import samples
    words = [tuple(map(int,w)) for w in strings]
    length = len(words[0])
    triples = all(samples(words[0],(0,u,v)) == samples(words[1],(0,u,v))
                  for u,v in product(range(length), repeat=2))
    assert triples
    return dict(all_displaced_triples_match=triples, displacement_pairs=length**2,
                rows=[analyze_word(s,add,native) for s in strings])


def eight_site(add, native):
    """The source Hamiltonian is open; the literal native port encoding is a named ring."""
    rows = []
    for target in (-77,-27):
        counts = Counter()
        lengths = Counter()
        hx = Counter()
        masks = set()
        for mask in range(256):
            w = tuple(1 + ((mask >> i) & 1) for i in range(8))
            if numerator([1 if v==1 else -1 for v in w],False) != target:
                continue
            masks.add(mask)
            ring = native["named"](w)
            nxt = native["forward"](ring,(1,-1))
            assert native["equal"](native["backward"](nxt,(1,-1)),ring)
            assert add["occupations"](w) == add["occupations"](native["word"](nxt))
            lengths[len(nxt)] += 1
            hx[add["energy"](w)] += 1
            counts[w.count(1)] += 1
        edges = [(y,y^(1<<i)) for y in masks for i in range(8) if y<(y^(1<<i)) and (y^(1<<i)) in masks]
        assert all(a.bit_count()!=b.bit_count() for a,b in edges)
        rows.append(dict(E0=target/DEN, initial=len(masks), native_one_step_lengths=lengths,
                         native_HX_distribution=hx, occupation_a1_counts=counts,
                         W_undirected_edges=len(edges), edges_changing_port_charges=len(edges)))
    return rows


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("tov",type=Path)
    root = args.parse_args().tov.resolve()/"experiments"
    folder = root/"EXP-mfpt-projection-closure"
    sys.path.insert(0,str(folder))
    add = runpy.run_path(str(root/"EXP-add-port-energy/check.py"))
    native = add["R"]
    records = json.loads((folder/"prior/R135_REFERENCE.json").read_text())["R131_24"]["rows"]
    original = matched_pair([row["word"] for row in records],add,native)
    for obs, reference in zip(original["rows"], records):
        assert obs["add_lengths"] == reference["lengths"]
        assert obs["r135"]["M_plus"] == reference["M_plus"]
    contrast = matched_pair(CONTROL,add,native)
    x,y = contrast["rows"]
    assert x["r135"] == y["r135"] and x["add_lengths"] == y["add_lengths"]
    assert x["HX_in_units_hX_at_J_equal_hX"] == y["HX_in_units_hX_at_J_equal_hX"]
    assert x["annni"]["zero_frequency_weight"] != y["annni"]["zero_frequency_weight"]
    print(json.dumps(dict(kappa="26/25", convention="native material label 1 -> +Z, 2 -> -Z",
                          open_eight=eight_site(add,native), R131_24=original, control_28=contrast),indent=2))


if __name__ == "__main__":
    main()
