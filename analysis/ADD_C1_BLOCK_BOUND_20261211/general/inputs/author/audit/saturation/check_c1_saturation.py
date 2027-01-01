#!/usr/bin/env python3
"""Check the first-window saturation criterion for periodic preparations of C1.
Usage: python3 check_c1_saturation.py /path/to/vm_lab_270_audit results.csv
The two simulation engines come from the frozen audit of commit b45f05f.
"""
import argparse
import csv
import hashlib
import itertools
import json
from pathlib import Path
import sys


def event_time(j, ell):
    return j * ell + j * (j - 1) // 2


def check_case(k, ell, tagged, sparse):
    word = ([3] + [0] * (ell - 1)) * k
    state = tagged.labels(word)
    a = set(range(0, k * ell, ell))
    b = a.copy()
    start = n = k * ell
    event_index = 0
    pairs = set()
    for t in range(start + 1):
        block = {(pa, pb) for pa, pb in state if pa and pb}
        expected_count = k if t == event_time(event_index, ell) else 0
        assert n == len(state) == start + k * event_index, (k, ell, t, 'length')
        assert len(block) == len(a & b) == expected_count, (k, ell, t, 'collision')
        if t == start:
            end_events = len(block)
            break
        assert not pairs.intersection(block), (k, ell, t, 'repeated pair')
        pairs.update(block)
        if expected_count:
            event_index += 1
        state, joined = tagged.advance(state)
        n, a, b, split, merge = sparse.advance(n, a, b, False)
        assert joined == merge == 0 and split == expected_count, (k, ell, t, 'step')
    j_inside = sum(1 for _ in itertools.takewhile(lambda j: event_time(j, ell) < start,
                                                   itertools.count()))
    threshold = (k - 1) * (k - 2) // 2
    assert n - start == k * j_inside == len(pairs)
    assert (len(pairs) == k*k) == (ell > threshold)
    if ell == threshold:
        assert n - start == k*(k-1) and end_events == k
    return (k, ell, threshold, start, j_inside, len(pairs), n-start, k*k,
            int(ell > threshold), end_events)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('audit_root', type=Path)
    parser.add_argument('output_csv', type=Path)
    args = parser.parse_args()
    base = args.audit_root.resolve()
    # Check imports against fixed input fingerprints, independently of the local manifest.
    engines = {'short_rings.py': '59a4da93a1d634da7e9186fa08d07898f44e9d3e965fba12823d046c681ea258', 'long_sparse.py': 'ab1ececd437759ef1e00ed9a3e9a39e60e0d1a1fcab8566b8dbea1ffc273acea'}
    for name, known in engines.items():
        data = (base/'code'/name).read_bytes()
        if hashlib.sha256(data).hexdigest() != known:
            raise SystemExit(f'Unexpected revision of {name}')
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(base/'code'))
    import short_rings as tagged
    import long_sparse as sparse
    count = 0
    with args.output_csv.open('x', newline='', encoding='utf-8') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(('k','ell','threshold','L0','groups_inside','distinct_pairs_inside',
                         'gain','upper_bound','saturated','collisions_at_excluded_t'))
        for k in range(1,13):
            threshold=(k-1)*(k-2)//2
            for ell in sorted({1, 2, threshold-1, threshold, threshold+1, threshold+2}):
                if ell > 0:
                    writer.writerow(check_case(k,ell,tagged,sparse))
                    count += 1
    print(json.dumps({'cases':count, 'result':'pass'}))


if __name__ == '__main__':
    main()
