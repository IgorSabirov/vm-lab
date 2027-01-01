"""Decode the residual parity from a pair of experiments using the original geometry."""
from collections import Counter
import itertools as it
import json
from pathlib import Path
import sys
from classify import counts, parity, F, D, Q

if not __debug__:
    raise RuntimeError('Assertions required')
src = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent.parent / 'inputs' / 'Horizon' / 'Horizon906' / 'src'
sys.path.insert(0, str(src.resolve()))
import rings as R


def mask(w):
    return ''.join('1' if x else '0' for x in w)


def find_pairs():
    starts = []
    for w in it.product(range(16), repeat=4):
        assert D(w) == R.D(w, 1) and Q(w) == R.Q(w)
        if mask(w) == '0111' and counts(w) == (5, 1, 1, 0):
            starts.append(w)
    starts.sort(key=parity, reverse=True)
    assert list(map(R.out, starts)) == ['0393', '0363']
    rows = []
    pair = starts
    for i in range(4):
        assert all(counts(w) == (5, 1, 1, 0) for w in pair)
        assert list(map(parity, pair)) == [1, 0]
        assert mask(pair[0]) == mask(pair[1])
        rows.append([i, *map(R.out, pair), mask(pair[0])])
        pair = list(map(F, pair))
        assert (pair == starts) == (i == 3)
    return starts, rows


def trace(starts, g, sign):
    pair = [(g, w) for w in starts]
    rows = []
    for i in range(4 if sign == 1 else 7):
        (g1, w1), (g0, w0) = pair
        rows.append([sign*i, R.out(g1), R.out(w1), R.out(g0), R.out(w0)])
        if len(g1) != len(g0):
            assert i == (3 if sign == 1 else 6)
            return rows, '+' if len(g1) > len(g0) else '-'
        if i == (3 if sign == 1 else 6):
            break
        assert g1 == g0
        pair = [R.step(z, sign) for z in pair]
    return rows, None


def audit(rows, sign):
    for i, t in enumerate(rows):
        for j in (1, 3):
            g, w = R.read(t[j]), R.read(t[j+1])
            m, c, r, h = counts(w)
            assert (m, c-r, h, parity(w)) == (5, 0, 0, int(j == 1))
            if i:
                prev = rows[i-1]
                prior = R.read(prev[j]), R.read(prev[j+1])
                assert R.canonical(R.step((g, w), -sign)) == R.canonical(prior)


def search():
    starts, fixed = find_pairs()
    hist = Counter()
    best = None
    # Without a split at t=0 no zero is available again before t=4.
    for g in it.product((3, 12), range(16), range(16), range(16)):
        plus, p = trace(starts, g, 1)
        if p is None:
            continue
        minus, q = trace(starts, g, -1)
        if q is None:
            continue
        audit(plus, 1)
        audit(minus, -1)
        hist[p+q] += 1
        score = sum(x.bit_count() for x in g), g
        if best is None or score < best[0]:
            best = score, plus, minus
    assert hist == {'++': 54, '+-': 54, '-+': 54, '--': 54}
    (ones, word), plus, minus = best
    assert R.out(word) == 'C23B'
    return dict(control_columns=['t', 'w1', 'w0', 'support'], control=fixed,
                all_upper=16**4, with_possible_early_split=2*16**3,
                both_earliest=sum(hist.values()), signs=dict(sorted(hist.items())),
                least_bits=ones, first=R.out(word),
                columns=['t', 'g1', 'w1', 'g0', 'w0'], plus=plus, minus=minus)


if __name__ == '__main__':
    print(json.dumps(search(), indent=2))
