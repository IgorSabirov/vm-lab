"""Finite observation quotients, prefix entropies and first-separation counts."""
from collections import Counter, defaultdict
from itertools import product
from math import comb, log2
from pathlib import Path
import json
import sys

from dynamics import bits, bracelet, pair, profile, step


def labels(values):
    ids = {}
    return tuple(ids.setdefault(value, len(ids)) for value in values)


def prefix_tower(readings, nxt):
    """Canonical class labels in preparation order, for horizons 0 through stabilization."""
    levels = [labels(readings)]
    while True:
        old = levels[-1]
        refined = labels((old[i], old[j]) for i, j in enumerate(nxt))
        if refined == old:
            return levels
        levels.append(refined)


def tower_summary(levels):
    n = len(levels[0])
    entropies, pairs, sizes = [], [], []
    for level in levels:
        weights = Counter(level).values()
        sizes.append(len(weights))
        pairs.append(sum(comb(w, 2) for w in weights))
        entropies.append(sum(w*log2(n/w) for w in weights)/n)
    inc = [v-u for u,v in zip(entropies, entropies[1:])]
    return dict(sizes=sizes, depth=len(inc), delay_pairs=[a-b for a,b in zip(pairs,pairs[1:])],
                same_at_zero=pairs[0], never_split=pairs[-1], H0=entropies[0], H_final=entropies[-1],
                future_debt=sum(inc), increments=inc, log2_classes=log2(sizes[-1]))


def weight_checks():
    output = {}
    for n in range(3,13):
        reg, full, next_q = [], [], []
        for w in product((0,1), repeat=n):
            a = profile(w)
            g = profile(tuple(1-x for x in w))
            g1 = g.count(1)
            q = pair(step(w,110))
            if all(w) or not any(w):
                assert q == (n,0,0,0) and sum(step(w,232)) == sum(w) and sum(step(w,90)) == 0
            else:
                m, r = sum(w), len(a)
                s2, s3 = (sum(max(x-j,0) for x in a) for j in (2,3))
                m1, e = m+r-s2, m+g1-2*s2+s3
                assert q == (n-2*m1+e,m1-e,m1-e,e)
                assert sum(step(w,232)) == 2*(m-r)+g1-s2
                assert sum(step(w,90)) == 2*m-2*g1-2*s2
            assert q == pair(step(w[::-1],110))
            reg.append((a,g1))
            full.append((a,g))
            next_q.append(q)
        assert labels(reg) == labels(zip(reg, next_q)) == labels(zip((x[0] for x in reg),next_q))
        output[n] = dict(words=2**n, active_and_single_gaps=len(set(reg)), both=len(set(full)),
                         next_q_only=len(set(next_q)))
    return output


def exact_fibres():
    tables = {}
    for n in range(6,11):
        words = list(product((0,1), repeat=n))
        indices = {w:i for i,w in enumerate(words)}
        q = list(map(pair,words))
        a = list(map(profile,words))
        tables[n] = {}
        for rule in (232,90,110):
            nxt = [indices[step(w,rule)] for w in words]
            A = prefix_tower(a,nxt)
            Q = prefix_tower(q,nxt)
            row = {'first_profile_debt':tower_summary(A)['increments'][0]}
            if n == 10:
                row.update(pairs=tower_summary(Q), active=tower_summary(A),
                           same_quotients=Q[-1]==A[-1], active_equals_bracelet=A[-1]==labels(map(bracelet,words)))
            if n == 6:
                c = Counter(nxt)
                row.update(images=len(c),preimage_histogram=dict(sorted(Counter(c.values()).items())),
                           micro_loss=sum(v*log2(v) for v in c.values())/len(words))
                if rule == 232:
                    groups = defaultdict(Counter)
                    for i,j in enumerate(nxt):
                        groups[q[i]][q[j]] += 1
                    row['split_q'] = [{'input':k,'successors':[{'q':o,'count':v} for o,v in sorted(c.items())]}
                                      for k,c in sorted(groups.items()) if len(c)>1]
                if rule == 110:
                    third = [nxt[nxt[j]] for j in nxt]
                    row['number_preimages_of_zero_at_t3'] = third.count(0)
            tables[n][rule] = row
    assert tables[10][232]['pairs']['delay_pairs'] == [23700,500]
    assert tables[10][90]['active_equals_bracelet'] and tables[10][110]['same_quotients']
    assert tables[6][90]['preimage_histogram'] == {4:16}
    return tables


def r130():
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'R141_R148_MODEL/code'))
    from r130_reference import named, forward, word
    traces=[]
    for seed in ('010111','011011'):
        state=named(tuple(int(x)+1 for x in seed))
        rows=[]
        for t in range(5):
            w=tuple(word(state))
            counts=Counter(zip(w,w[1:]+w[:1]))
            rows.append(dict(word=w, pairs=sorted((a,b,v) for (a,b),v in counts.items()), length=len(w)))
            if t<4: state=forward(state,(1,))
        traces.append(rows)
    first={r:next(i for i,(a,b) in enumerate(zip(*traces)) if a[r]!=b[r]) for r in traces[0][0]}
    assert first=={'word':0,'pairs':1,'length':4}
    return dict(traces=traces, first=first)


if __name__=='__main__':
    print(json.dumps(dict(weights=weight_checks(), tables=exact_fibres(), named_c1=r130()), indent=2))
