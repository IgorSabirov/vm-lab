"""Reference calculation from PR 282. Both invariant partitions are computed on the same slots."""
import csv
import json
import sys
from itertools import permutations
from pathlib import Path

src = Path(__file__).resolve().parents[2] / "package" / "inputs"
out = Path(sys.argv[1])
out.mkdir()

def read(name):
    with (src / name).open() as f:
        return list(csv.DictReader(f))

def write(name, head, rows):
    with (out / name).open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(head.split())
        w.writerows(rows)

def decode(r):
    return tuple(int(x, 16) for x in r["images"])

def orbits(*perms):
    left = set(X)
    parts = []
    while left:
        todo = [min(left)]
        part = set()
        while todo:
            i = todo.pop()
            if i in left:
                part.add(i)
                left.remove(i)
                todo.extend(p[i] for p in perms)
        parts.append(part)
    return parts

def mask(s):
    return "".join(str(int(i in s)) for i in range(4))

slots = read("slots.csv")
X = tuple(range(len(slots)))
assert [int(r["index"]) for r in slots] == list(X)
ends = [int(r["end"]) for r in slots]
labels = [(end//2, int(r["marker"])//2, end%2) for r, end in zip(slots, ends)]
rules = read("minimal.csv")
T, = (decode(r) for r in rules if int(r["selected"]))
sectors = orbits(T)
assert len(sectors) == 2
assert all(sorted(ends[i] for i in c) == list(range(8)) for c in sectors)
write("sectors.csv", "orbit slot end next_slot next_end",
      [(j, i, ends[i], T[i], ends[T[i]]) for j, c in enumerate(sectors) for i in sorted(c)])

sym = []
for g in permutations(range(4)):
    if all(g[3-v] == 3-g[v] for v in range(4)):
        sym.append([labels.index((g[v], g[w], t)) for v,w,t in labels])
assert len(sym) == 8
rows, supports, differences = [], {}, set()
for row in rules:
    U = decode(row)
    assert sorted(U) == list(X)
    D = tuple(T.index(y) for y in U)
    differences.add(D)
    moved = frozenset(i for i in X if D[i] != i)
    sites = {ends[i]//2 for i in moved}
    assert all(ends[i]%2 == 0 for i in moved)
    assert len(moved) == 2*len(sites)
    assert all(((i in sectors[0]) != (U[i] in sectors[0])) == (i in moved) for i in X)
    supports[moved] = mask(sites)
    rank = len(X) - len(orbits(D))
    joint = len(orbits(T, U))
    stab = sum(all(U[g[i]] == g[U[i]] for i in X) for g in sym)
    rows.append((mask(sites), row["images"], len(sites), len(moved), rank,
                 joint, len(sectors)-joint, stab))
assert len(supports) == len(differences) == len(rows) == 16
assert all(tuple(d[e[i]] for i in X) in differences for d in differences for e in differences)
atoms = [s for s in supports if s and not any(t and t<s for t in supports)]
assert len(atoms) == 4
write("atoms.csv", "mask slot_a slot_b end", sorted(
    (supports[s], min(s), max(s), ends[min(s)]) for s in atoms))
write("rules.csv", "mask images sites moved rank common lost stabilizer", sorted(rows))
print("16 lifts, 256 products, 4 minimal nonempty supports, both projections bijective.")
