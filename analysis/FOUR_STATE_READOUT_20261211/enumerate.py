"""Finite enumeration for the anonymous graph P->P, T->A, A<->B. Python 3.10+."""
import argparse
from collections import Counter
from itertools import combinations, permutations, product
import json
from math import log2
from pathlib import Path

STATES = ('P', 'T', 'A', 'B')
F = dict(zip(STATES, ('P', 'A', 'B', 'A')))
BITS = ('00', '01', '10', '11')
MASKS = (0, 2, 1, 3)  # unchanged, first bit, second bit, both


def encoding(paint):
    inverse = {bits: s for s, bits in paint.items()}
    return {bits: paint[F[inverse[bits]]] for bits in BITS}


def canonical_code(paint):
    # D4 changes coordinates or their signs while preserving a square's diagonals.
    return next(s for s in STATES if int(paint[s], 2) ^ int(paint['P'], 2) == 3)


def entropy(values):
    n = len(values)
    return -sum((c/n)*log2(c/n) for c in Counter(values).values())


def information(table, inputs):
    rows = [s + table[s] for s in inputs]
    def h(*axes):
        return entropy([tuple(row[i] for i in axes) for row in rows])
    def mi(i, j):
        return h(i) + h(j) - h(i,j)
    def cmi(i, j, k):
        return h(i,k) + h(j,k) - h(k) - h(i,j,k)
    return {"I_input_output": round(h(2,3),12),
            "I_v_next_u_given_u": round(cmi(1,2,0),12),
            "I_u_next_v_given_v": round(cmi(0,3,1),12),
            "I_u_next_v": round(mi(0,3),12), "I_v_next_v": round(mi(1,3),12)}


def anonymous_graph():
    autos = []
    for perm in permutations(STATES):
        g = dict(zip(STATES, perm))
        if all(g[F[s]] == F[g[s]] for s in STATES):
            autos.append(g)
    classes, sizes = {}, Counter()
    for perm in permutations(BITS):
        paint = dict(zip(STATES, perm))
        k = canonical_code(paint)
        sizes[k] += 1
        table = encoding(paint)
        for i in (0, 1):
            mask = (1, 2)[i]  # flip the opposite input bit
            assert any(table[s][i] != table[format(int(s,2)^mask, '02b')][i] for s in BITS)
        if k not in classes:
            copies = [[i,j,sign] for i,j,sign in product(range(2), repeat=3)
                      if all(int(table[s][i]) == (int(s[j]) ^ sign) for s in BITS)]
            classes[k] = {"paint": paint, "step": table, "signed_copies_out_in_flip": copies,
                          "uniform_information_bits": information(table, BITS)}
    for k in classes:
        classes[k]["size"] = sizes[k]
    # Enumerate each partition once, numbering blocks by first occurrence.
    congruences = []
    partitions = 0
    for p in product(range(4), repeat=4):
        if p[0] or any(p[i] > 1 + max(p[:i]) for i in range(1,4)):
            continue
        partitions += 1
        block = dict(zip(STATES,p))
        if all(block[a] != block[b] or block[F[a]] == block[F[b]] for a,b in combinations(STATES,2)):
            congruences.append([[s for s in STATES if block[s] == i] for i in range(max(p)+1)])
    delay = {}
    for positive in combinations(STATES[1:], 2):
        pairs = {s: str(int(s in positive)) + str(int(F[s] in positive)) for s in STATES}
        delay[''.join(positive)] = {"time_pairs": pairs, "distinct": len(set(pairs.values()))}
    assert len(autos) == 1 and sizes == {"A":8, "B":8, "T":8}
    assert partitions == 15 and len(congruences) == 6
    assert all(sorted(map(len,c)) != [2,2] for c in congruences)
    assert sorted(c["distinct"] for c in delay.values()) == [3,3,4] and delay["TA"]["distinct"] == 4
    return {"step": F, "automorphisms": autos, "square_classes_by_opposite_of_P": classes,
            "partitions": partitions, "congruences": congruences, "delay_observables": delay}


def register():
    transition = (0, 2, 1, 1)
    rows = [[transition[s^m] for m in MASKS] for s in range(4)]
    good, controlled = [], []
    for q in product(range(3), repeat=4):
        if len(set(q[:3])) != 3:
            continue
        def factors(masks):
            return all(q[a] != q[b] or all(q[transition[a^m]] == q[transition[b^m]] for m in masks)
                       for a,b in combinations(range(4),2))
        if factors((0,)):
            good.append(q)
            if factors(MASKS):
                controlled.append(q)
    assert len(good) == 6 and not controlled
    assert all(transition[transition[transition[s]]] == transition[s] for s in range(4))
    return {"states": BITS, "commands": ["none","flip_u","flip_v","flip_both"],
            "next_state_by_command": [[BITS[i] for i in row] for row in rows],
            "trit_encodings_tested": 81, "passive_encodings": good, "controlled_encodings": controlled,
            "cycle_information_bits": information(dict(zip(BITS,(BITS[i] for i in transition))), ('01','10'))}


def ring_step(rule, bits):
    n = len(bits)
    def cell(i):
        code = int(bits[(i-1)%n] + bits[i] + bits[(i+1)%n], 2)
        return str((rule >> code) & 1)
    return ''.join(cell(i) for i in range(n))


def cycles(rule, n):
    done, lengths = set(), Counter()
    for i in range(1 << n):
        state = format(i, f'0{n}b')
        walk = {}
        while state not in walk and state not in done:
            walk[state] = len(walk)
            state = ring_step(rule, state)
        if state in walk:
            lengths[len(walk) - walk[state]] += 1
        done.update(walk)
    return dict(sorted(lengths.items()))


def eca():
    counts, matches = Counter(), []
    for rule in range(256):
        left, center, right = [any(((rule>>s) ^ (rule>>(s^m))) & 1 for s in range(8)) for m in (4,2,1)]
        counts["both" if left and right else "one" if left or right else "center" if center else "constant"] += 1
        step = {s: ring_step(rule,s) for s in BITS}
        for perm in permutations(BITS):
            paint = dict(zip(STATES,perm))
            if all(step[paint[s]] == paint[F[s]] for s in STATES):
                matches.append([rule,perm])
    mixed = {s: ring_step(48,s)[0] + ring_step(170,s)[1] for s in BITS}
    assert not matches and list(mixed.values()) == ['00','10','01','01']
    assert counts == {"both":228,"one":24,"center":2,"constant":2}
    return {"sensitivity": counts, "uniform_N2_encodings_checked": 256*24,
            "uniform_N2_matches": matches, "nonuniform_N2_rules_48_170": mixed,
            "N6_cycles_by_period": {rule:cycles(rule,6) for rule in (48,34,204,170,15)}}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    data = {"graph":anonymous_graph(), "register":register(), "elementary_CA":eca()}
    path = Path(__file__).with_name("exact.json")
    output = json.dumps(data, ensure_ascii=False, indent=2) + '\n'
    if args.write:
        path.write_text(output, encoding="utf-8")
    elif path.read_text(encoding="utf-8") != output:
        cli.exit(1, "Published data differ.\n")
    else:
        print("OK: graph, interventions, trit quotients, all ECA comparisons and N=6 cycle counts.")
