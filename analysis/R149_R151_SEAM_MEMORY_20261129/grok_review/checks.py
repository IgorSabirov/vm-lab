"""Exact enumeration of run-profile predictions and unlabelled probes on finite rings."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from dynamics import bits, bracelet, pair, stat, step
from spectral import det, flip, probes


def runs(word, bit):
    """Positive cyclic component lengths, counting a constant ring as one component."""
    if all(x == bit for x in word):
        return (len(word),)
    start = word.index(1 - bit)
    linear = bits(word[start:] + word[:start])
    return tuple(sorted(len(s) for s in linear.split(str(1 - bit)) if s))


def forecast(zero, one, n):
    """Lengths of next zero runs and pair counts, using only the two multisets."""
    if not one or not zero:
        return (n,), (n, 0, 0, 0)
    lengths = sorted([g - 1 for g in zero if g >= 2] + [a - 2 for a in one if a >= 3])
    z, r = sum(lengths), len(lengths)
    return tuple(lengths), (z - r, r, r, n - z - r)


def forecast_checks():
    tables = {}
    for n in range(1, 17):
        both, pairs2 = [], []
        for w in product((0, 1), repeat=n):
            zero, one = runs(w, 0), runs(w, 1)
            nxt = step(w, 110)
            assert forecast(zero, one, n) == (runs(nxt, 0), pair(nxt))
            if n <= 12:
                both.append((zero, one))
                pairs2.append(pair(step(nxt, 110)))
        if n <= 12:
            tables[n] = stat(both, pairs2)
    assert all(tables[n]['split'] == 0 for n in range(1, 7)) and tables[7]['split'] > 0
    return {'all_words_by_size': {n: 2**n for n in range(1, 17)},
            'total_words': sum(2**n for n in range(1, 17)), 'q_at_two_given_both': tables}


def trace(s, steps=2):
    w = tuple(map(int, s))
    rows = []
    for _ in range(steps + 1):
        rows.append({'word': bits(w), 'q': pair(w), 'zero': runs(w, 0), 'one': runs(w, 1)})
        w = step(w, 110)
    return rows


def signature(w):
    return det(w), tuple(probes(w, 1)), tuple(probes(w, 0))


def double_activation(w):
    zeros = [i for i, value in enumerate(w) if not value]
    return dict(sorted(Counter(det(flip(flip(w, i), j)) for i, j in combinations(zeros, 2)).items()))


def probe_checks():
    counts = {}
    for n in range(1, 13):
        basic, extended = Counter(), Counter()
        for word in product((0, 1), repeat=n):
            if word != bracelet(word):
                continue
            key = signature(word)
            basic[key] += 1
            extended[key, runs(word, 0), runs(word, 1)] += 1
        counts[n] = {'dihedral_classes': sum(basic.values()), 'signatures': len(basic),
                     'ambiguous_signatures': sum(c > 1 for c in basic.values()),
                     'with_both_profiles': len(extended),
                     'ambiguous_with_both': sum(c > 1 for c in extended.values())}
    assert next(n for n, row in counts.items() if row['ambiguous_signatures']) == 8
    assert next(n for n, row in counts.items() if row['ambiguous_with_both']) == 10
    witnesses = {}
    for s, t in [('00001001','00010001'), ('0001001011','0001001101')]:
        a, b = tuple(map(int,s)), tuple(map(int,t))
        assert bracelet(a) != bracelet(b) and signature(a) == signature(b)
        da, db = double_activation(a), double_activation(b)
        assert da != db
        witnesses[s + '/' + t] = {'single_signature': signature(a), 'two_activations': [da, db],
                                  'rule110': [trace(s), trace(t)]}
    return {'by_size': counts, 'witnesses': witnesses}


def window_check():
    ordered = [(1, 1, 4, 6), (1, 5, 1, 5)]
    words = [''.join('0' + '1'*a for a in runs) for runs in ordered]
    def counts(s, k):
        return Counter((s + s)[i:i+k] for i in range(len(s)))
    first = next(k for k in range(1, 7) if counts(words[0], k) != counts(words[1], k))
    multiplicities = [counts(w, 5)['01010'] for w in words]
    assert first == 5 and multiplicities == [1, 0]
    return {'ordered_runs': ordered, 'words': words, 'first_different_run_length': 4,
            'first_window': first, 'counts_01010': multiplicities}


if __name__ == '__main__':
    print(json.dumps({'rule110': forecast_checks(), 'reflection': [trace(s) for s in ('0010111','1110100')],
                      'unlabelled_probes': probe_checks(), 'window': window_check()}, indent=2))
