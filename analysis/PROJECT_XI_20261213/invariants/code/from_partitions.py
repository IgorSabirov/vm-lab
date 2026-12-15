"""No previous permutations or switch masks as input. Use exact rational elimination."""
import csv
import json
import sys
from fractions import Fraction
from itertools import permutations
from pathlib import Path

path = Path(__file__).resolve().parents[2] / "package" / "inputs" / "partitions.json"
out = Path(sys.argv[1])
out.mkdir()
data = json.loads(path.read_text())
P, C = [{i: frozenset(b) for b in data[key] for i in b} for key in ("P", "C")]
H = tuple(sorted(P))
alpha = {i: next(iter(P[i] - {i})) for i in H}
matchings, sym = [], []
for b in permutations(H):
    if all(b[i] in C[i] and b[i] != i and b[b[i]] == i for i in H):
        matchings.append(b)
    if all(b[alpha[i]] == alpha[b[i]] and {b[j] for j in C[i]} == C[b[i]] for i in H):
        sym.append(b)

def n(x,y):
    return sum(b[x] == alpha[y] for b in matchings)

support = {(x,y) for x in H for y in H if n(x,y)>n(y,x)}
G = [i for i in H if len(C[i]) == 2]
D = [i for i in H if len(C[i]) == 4]
assert (len(G), len(D), len(matchings), len(support), len(sym)) == (4,4,3,12,8)
# Canonical indices come from the unique occurrences of D -> G edges.
light = sorted((x,y) for x,y in support if x in D)
slots = sorted(light + [(y,x) for x,y in light])
idx = {s:i for i,s in enumerate(slots)}
X = range(len(slots))
fixed = {idx[x,y]:idx[y,x] for x,y in light}
sources = sorted(set(X) - set(fixed))
targets = sorted(set(X) - set(fixed.values()))
assert len(idx) == 16 and len(sources) == len(targets) == 8
actions = [tuple(idx[g[x],g[y]] for x,y in slots) for g in sym]

def external(i):
    return P[slots[i][1]]

def rank(rows):
    pivots = {}
    for row in rows:
        a = list(map(Fraction, row))
        for j in X:
            if not a[j]:
                continue
            if j not in pivots:
                pivots[j] = [x/a[j] for x in a]
                break
            a = [x-a[j]*y for x,y in zip(a, pivots[j])]
    return len(pivots)

def diff(u,v):
    return [[int(u[i]==j) - int(v[i]==j) for j in X] for i in X]

def lift(p):
    q = {**fixed, **dict(zip(sources,p))}
    return tuple(q[i] for i in X)

lifts = []
tried = 0
for p in permutations(targets):
    tried += 1
    u = lift(p)
    if {(slots[i][0], slots[u[i]][0]) for i in X} == support:
        lifts.append(u)
assert tried == 40320 and len(set(lifts)) == len(lifts) == 16
T, = (u for u in lifts if all(external(i)==external(u[i]) for i in sources))
I = tuple(X)
A = diff(T, I)
d = len(slots) - rank(A)
assert d == 2
# The restriction of invariant functions to either pair of slots over an end
# has rank two precisely when its two evaluations separate the sectors.
for h in H:
    basis = [[int(j==i) for j in X] for i in X if slots[i][0] == h]
    assert rank(A+basis) == 16
rows = []
for u in lifts:
    moved = [i for i in X if u[i] != T[i]]
    changed = {slots[i][0] for i in moved}
    key = "".join(str(int(h in changed)) for h in G)
    images = "".join(format(j,"x") for j in u)
    common = len(slots) - rank(A + diff(u, I))
    stab = sum(tuple(g[j] for j in u) == tuple(u[j] for j in g) for g in actions)
    rows.append((key, images, len(changed), len(moved), rank(diff(u,T)), common, d-common, stab))
with (out/"rules.csv").open("w", newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow("mask images sites moved rank common lost stabilizer".split())
    w.writerows(sorted(rows))
print("40320 end permutations, 3 matchings, 8 symmetries, 12 directed edges.")
print("40320 residual assignments, 16 valid lifts. Rank calculation over Q.")
