"""Read completed rays only. There is deliberately no import of a model here.

Each game has a single preparation, growth protocol, time direction and step.
All observed values f(S) enter before any attribution or averaging takes place.
"""
import csv
from collections import Counter
import gzip
import io
import json
from functools import lru_cache
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np


KEY = ('panel', 'case', 'growth', 'sign', 'step')
PLAYERS = {
    'direct': ('RQ', 'QR', 'RD', 'DR', 'QD', 'DQ'),
    'bands': ('1', '2', '3'),
    'cube': tuple('VQmrDWRFIABC'),
    'pairs': ('A', 'B', 'C'),
}
FIELDS = tuple('length port c3 rad q_initial q_n q_el mass max_height contacts '
               'distance adsorbed anchored wet twin new_crystal new_twin c1 c2 q_edge radial strain energy kinetic fcc hcp reflected accepted dissolved detached first_or_73'.split())
OUTPUT = ('mobius.csv.gz', 'shapley.csv', 'orders.csv', 'decomposition.json')
# A, B, C enable both directions simultaneously in this order.
PAIRED = np.array([3*(j & 1)+12*((j >> 1) & 1)+48*((j >> 2) & 1) for j in range(8)])
SUPPORT = np.array([int(bool(j&3))+2*bool(j&12)+4*bool(j&48) for j in range(64)])


def _read(source):
    groups = {}
    with source.open(encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f)
        header = reader.fieldnames or []
        if not set((*KEY, 'factor')).issubset(header) or len(set(header)) != len(header):
            raise ValueError('Missing or duplicated column in rays.csv')
        fields = [k for k in FIELDS if k in header or (k=='first_or_73' and 'first' in header)]
        for row in reader:
            if row['panel'] not in PLAYERS:
                continue
            key = tuple(row[k] for k in KEY)
            i = int(row['factor'])
            block = groups.setdefault(key, {})
            if not 0 <= i < 1 << len(PLAYERS[key[0]]) or i in block:
                raise ValueError(f'Invalid or repeated mask {i} in {key}')
            # First-contact times are right censored. At the final tick, 73 denotes >72.
            if row.get('first') and row['step']=='9':
                row['first_or_73'] = '73' if int(row['first'])<0 else row['first']
            block[i] = tuple(row.get(k,'') for k in fields)
    if not groups:
        raise ValueError('No matching panel in rays.csv')
    for key in sorted(groups):
        block = groups[key]
        players = PLAYERS[key[0]]
        size = 1 << len(players)
        if len(block) != size:
            raise ValueError(f'Incomplete game {key}: {len(block)} of {size} masks')
        cols = []
        values = []
        for j, k in enumerate(fields):
            if any(not (r[j] or '').strip() for r in block.values()):
                continue
            col = [float(block[i][j]) for i in range(size)]
            if not all(map(math.isfinite, col)):
                raise ValueError(f'Nonfinite observation in {key} {k}')
            cols.append(k)
            values.append(col)
        if not cols:
            continue
        yield key, players, tuple(cols), np.array(values, dtype=np.longdouble).T.copy()


@lru_cache(maxsize=3)
def _design(n):
    m = np.arange(1 << n)
    counts = np.array([i.bit_count() for i in range(1 << n)])
    # Explicit enumeration of every submask for a check independent of the transform.
    subsets = []
    for i in range(1 << n):
        j = i
        indexes = [0]
        while j:
            indexes.append(j)
            j = (j-1) & i
        subsets.append(np.array(indexes, dtype=np.int32))
    sides = []
    for bit in range(n):
        low = m[(m & (1 << bit)) == 0]
        high = low | (1 << bit)
        w = np.array([n*math.comb(n-1, r) for r in range(n)])
        sides.append((low, high, w[counts[low]]))
    return counts, subsets, sides


def _game(players, data, check):
    n = len(players)
    counts, subsets, sides = _design(n)
    h = data.copy()
    for lo, hi, _ in sides:
        h[hi] -= h[lo]

    # Validate exactly the precision written to disk, not just internal values.
    h = h.astype(np.float64).astype(np.longdouble)
    reconstructed = np.array([h[i].sum(axis=0) for i in subsets])
    check('reconstruction', reconstructed, data)
    by_order = np.array([h[counts == i].sum(axis=0) for i in range(n+1)])
    check('order_closure', by_order[1:].sum(axis=0), data[-1]-data[0])
    phi = []
    for lo, hi, denom in sides:
        # Harsanyi dividends, distributed equally among the participating factors.
        p = (h[hi]/counts[hi,None]).sum(axis=0)
        # Second computation from f(S+i)-f(S), with no use of dividends.
        forward = ((data[hi]-data[lo])/denom[:,None]).sum(axis=0)
        check('shapley', p, forward)
        phi.append(p)
    phi = np.array(phi)
    check('efficiency', phi.sum(axis=0), data[-1]-data[0])
    return h, phi, by_order, counts


def _number(v):
    x = float(v)
    return int(x) if x.is_integer() else repr(x)


def run(dest):
    """Produce the four OUTPUT files next to rays.csv. Return check diagnostics."""
    dest = Path(dest)
    panels = Counter()
    seen = set()
    maxima = {}
    games = nterms = cells = 0
    atol, rtol = 1e-10, 1e-12
    with TemporaryDirectory(dir=dest, prefix='.mobius-') as tmp:
        target = Path(tmp)
        with (target/OUTPUT[0]).open('wb') as stream, \
             gzip.GzipFile(filename='', fileobj=stream, mode='wb', mtime=0, compresslevel=6) as gz, \
             io.TextIOWrapper(gz, encoding='utf-8', newline='') as terms, \
             (target/OUTPUT[1]).open('w', encoding='utf-8', newline='') as shares, \
             (target/OUTPUT[2]).open('w', encoding='utf-8', newline='') as orders:
            m, s, o = [csv.writer(f, lineterminator='\n') for f in (terms, shares, orders)]
            m.writerow((*KEY, 'factor', 'order', 'members', *FIELDS))
            s.writerow((*KEY, 'metric', 'player', 'alone', 'last', 'phi'))
            o.writerow((*KEY, 'metric', 'base', 'full', 'delta', 'singles', 'mixed',
                        *(f'h{r}' for r in range(1,13))))

            def write(key, players, cols, data, folded=None):
                nonlocal games, nterms, cells

                def check(label, actual, expected):
                    diff = np.abs(actual-expected)
                    err = float(np.max(diff))
                    if not math.isfinite(err) or np.any(diff > atol+rtol*np.abs(expected)):
                        raise ArithmeticError(f'{key} {label}: {err}')
                    maxima[label] = max(maxima.get(label, 0.), err)

                h, phi, levels, counts = _game(players, data, check)
                if folded is not None:
                    check('pair_projection', h, folded)
                panels[key[0]] += 1
                seen.update(cols)
                games += len(cols)
                nterms += len(h)
                cells += h.size
                colmap = [cols.index(f) if f in cols else None for f in FIELDS]
                for mask, item in enumerate(h):
                    name = '+'.join(p for j,p in enumerate(players) if mask & (1<<j))
                    m.writerow((*key, mask, counts[mask], name,
                                *('' if i is None else _number(item[i]) for i in colmap)))
                for j, name in enumerate(players):
                    bit = 1 << j
                    alone = data[bit]-data[0]
                    last = data[-1]-data[(len(data)-1)^bit]
                    for i,k in enumerate(cols):
                        s.writerow((*key,k,name,_number(alone[i]),_number(last[i]),_number(phi[j,i])))
                for i,k in enumerate(cols):
                    sums = (data[0,i], data[-1,i], data[-1,i]-data[0,i],
                            levels[1,i], levels[2:,i].sum(), *levels[1:,i])
                    o.writerow((*key,k,*map(_number,sums),*(['']*(12-len(players)))))
                return h

            for key, players, cols, data in _read(dest/'rays.csv'):
                h = write(key, players, cols, data)
                if key[0]=='direct':
                    # Collapse directional terms by pair support, not by their order.
                    folded = np.array([h[SUPPORT == i].sum(axis=0) for i in range(8)])
                    write(('direct_pairs', *key[1:]), PLAYERS['pairs'], cols, data[PAIRED], folded)
        if not games:
            raise ValueError('No complete numerical observations in the requested panels')
        report = dict(groups=sum(panels.values()), panels=dict(panels), games=games,
                      mobius_rows=nterms, coefficients_including_base=cells,
                      metrics=sorted(seen), max_abs=maxima, atol=atol, rtol=rtol,
                      bits={**PLAYERS, 'direct_pairs':PLAYERS['pairs']},
                      direct_subcube=PAIRED.tolist())
        (target/OUTPUT[3]).write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',
                                     encoding='utf-8')
        for filename in OUTPUT:
            (target/filename).replace(dest/filename)
    return report


if __name__ == '__main__':
    import sys
    print(json.dumps(run(sys.argv[1]), indent=2))
