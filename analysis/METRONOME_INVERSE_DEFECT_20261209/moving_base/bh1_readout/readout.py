"""Exact composition of the R131 cyclic words with the recorded relay-rail channel."""
import csv
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
ANALYSIS = HERE.parents[2]
sys.path.insert(0, str(ANALYSIS / 'BH1_YANG_MILLS_COMPARISON_20261119'))
from check_r131_r134_sector import WORDS, lengths, pattern

DATA = HERE.parent / 'relay_slip' / 'data' / 'impulses.csv'
FR = Fraction


def read_channels():
    """Return calibrated binary maps [-impulse,+impulse] for each support phase."""
    tables = defaultdict(lambda: defaultdict(dict))
    with DATA.open() as src:
        for row in csv.DictReader(src):
            assert FR(row['phase']) == FR(7, 25) and FR(row['width']) == FR(1, 16)
            assert float(row['err']) < 0.0008 and row['label'] in ('0', '-1')
            delay = FR(row['delay'])
            phase = FR(row['window'])
            impulse = FR(row['dv'])
            assert impulse not in tables[delay][phase]
            tables[delay][phase][impulse] = int(row['label'] == '-1')
    assert set(tables) == {FR('0.018'), FR('0.0196'), FR('0.01965')}
    channels = {}
    for delay, windows in tables.items():
        assert set(windows) == {FR(j, 8) for j in range(8)}
        assert all(set(w) == {FR('-0.01'), 0, FR('0.01')} for w in windows.values())
        channels[delay] = [(windows[p][FR('-0.01')], windows[p][FR('0.01')])
                           for p in sorted(windows)]
    return channels


def words_at_cuts(word, k):
    return Counter(tuple(int(s)-1 for s in (word + word)[i:i+k]) for i in range(len(word)))


def distribution(word, k, channels, protocol):
    """Independent preparations of mechanics, with shared or independent drive phases."""
    out = Counter()
    prob_slip = [FR(sum(channel[s] for channel in channels), len(channels)) for s in (0, 1)]
    for inputs, count in words_at_cuts(word, k).items():
        weight = FR(count, len(word))
        if protocol == 'shared':
            for channel in channels:
                out[tuple(channel[s] for s in inputs)] += weight / len(channels)
        else:
            for bits in product((0, 1), repeat=k):
                out[bits] += weight * prod(prob_slip[s] if b else 1-prob_slip[s]
                                           for s, b in zip(inputs, bits))
    assert sum(out.values()) == 1
    return out


def main():
    assert [lengths(w) for w in WORDS] == [(24, 19, 23), (24, 19, 24)]
    q = [FR(pattern(w, '2121'), len(w)) for w in WORDS]
    assert q == [FR(1, 12), FR(1, 24)]
    for k in (1, 2, 3):
        assert words_at_cuts(WORDS[0], k) == words_at_cuts(WORDS[1], k)
    counts = [words_at_cuts(w, 4) for w in WORDS]
    for bits in product((0, 1), repeat=4):
        assert counts[0][bits] - counts[1][bits] == (-1)**sum(bits)

    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(['delay_over_period', 'phase_protocol', 'horizon', 'outcome',
                     'p_A', 'p_B', 'A_minus_B', 'total_variation'])
    for delay, channels in sorted(read_channels().items()):
        contrast = [b-a for a, b in channels]
        for protocol in ('shared', 'independent'):
            if protocol == 'shared':
                gain = FR(sum(d**4 for d in contrast), len(contrast))
            else:
                gain = (FR(sum(contrast), len(contrast)))**4
            for k in (1, 2, 3, 4):
                a, b = [distribution(w, k, channels, protocol) for w in WORDS]
                outcomes = list(product((0, 1), repeat=k))
                tv = sum(abs(a[y]-b[y]) for y in outcomes) / 2
                assert tv == (gain / 3 if k == 4 else 0)
                for bits in outcomes:
                    diff = a[bits]-b[bits]
                    expected = (q[0]-q[1]) * (-1)**sum(bits) * gain if k == 4 else 0
                    assert diff == expected
                    writer.writerow([str(float(delay)), protocol, k, ''.join(map(str, bits)),
                                     a[bits], b[bits], diff, tv])


if __name__ == '__main__':
    main()
