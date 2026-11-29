"""Exact fibre counts for fixed periodic elementary cellular automata; entropies in bits."""
from collections import Counter, defaultdict
from itertools import product, groupby
from math import log2
import json
from pathlib import Path
import sys


def step(w, rule):
    return tuple((rule >> (4*w[i-1]+2*v+w[(i+1)%len(w)])) & 1 for i,v in enumerate(w))


def pair(w):
    c = Counter(zip(w,w[1:]+w[:1]))
    return (c[0,0],c[0,1],c[1,0],c[1,1])


def profile(w):
    if all(w):
        return ("closed",)
    k=w.index(0)
    return tuple(sorted(len(tuple(g)) for b,g in groupby(w[k:]+w[:k]) if b))


def necklace(w):
    return min(w[i:]+w[:i] for i in range(len(w)))


def bracelet(w):
    return min(necklace(w),necklace(w[::-1]))


def bits(w):
    return ''.join(map(str,w))


def stat(present, future):
    rows=defaultdict(Counter)
    for a,b in zip(present,future):
        rows[a][b]+=1
    entropy=sum(c*log2(sum(row.values())/c) for row in rows.values() for c in row.values())/len(present)
    return dict(classes=len(rows),split=sum(len(row)>1 for row in rows.values()),bits=round(entropy,10))


def refinement(labels, successors):
    # The j-th partition keeps precisely the output trace through step j.
    sizes=[len(set(labels))]
    while True:
        ids={}
        refined=[ids.setdefault((a,labels[b]),len(ids)) for a,b in zip(labels,successors)]
        if len(ids)==sizes[-1]:
            return sizes
        sizes.append(len(ids))
        labels=refined


def orbit_pair(a,b,rule):
    seen={}; now=(a,b); first_merge=None; trajectory=[]
    while now not in seen:
        seen[now]=len(trajectory)
        if now[0]==now[1] and first_merge is None:
            first_merge=len(trajectory)
        trajectory.append([bits(w) for w in now])
        now=tuple(step(w,rule) for w in now)
    return dict(trajectory=trajectory,cycle_start=seen[now],period=len(trajectory)-seen[now],first_merge=first_merge)


def main():
    tables={}; reflection=None
    for n in range(4,11):
        words=list(product((0,1),repeat=n))
        index={w:i for i,w in enumerate(words)}
        readers={"pairs":pair,"active":profile,"both":lambda w:(profile(w),profile(tuple(1-b for b in w))),
                 "rotation":necklace,"dihedral":bracelet}
        current={r:[f(w) for w in words] for r,f in readers.items()}
        tables[n]={}
        for rule in (232,90,110):
            nxt=[index[step(w,rule)] for w in words]
            after={r:[vals[i] for i in nxt] for r,vals in current.items()}
            self_stats={r:stat(vals,after[r]) for r,vals in current.items()}
            assert self_stats["rotation"]["split"]==0
            if rule!=110:
                assert self_stats["dihedral"]["split"]==0
            elif reflection is None and self_stats["dihedral"]["split"]:
                w=next(w for w in words if bracelet(step(w,110))!=bracelet(step(w[::-1],110)))
                reflection=[bits(x) for x in (w,w[::-1],step(w,110),step(w[::-1],110))]
            tables[n][rule]={"future_pairs":{r:stat(v,after["pairs"]) for r,v in current.items()},
                              "own_future":self_stats,
                              "pair_trace_partitions":refinement(current['pairs'],nxt),
                              "active_trace_partitions":refinement(current['active'],nxt),
                              "micro_loss":stat(nxt,list(range(len(words))))}
    a,b=(tuple(map(int,w)) for w in ("000101","001001"))
    witness={rule:orbit_pair(a,b,rule) for rule in (232,90,110)}
    expected_orbits = {232: (2, 1, 2), 90: (1, 2, None), 110: (3, 9, None)}
    for rule, orbit in witness.items():
        assert (orbit['cycle_start'], orbit['period'], orbit['first_merge']) == expected_orbits[rule]
    assert reflection and [tables[10][232]["future_pairs"][r]["classes"] for r in ('pairs','active','both','dihedral')]==[27,43,65,78]
    assert abs(tables[6][232]["own_future"]["active"]["bits"]-9/64*(log2(3)-2/3))<1e-9
    assert [pair(step(tuple(map(int,w)),232)) for w in ("00101011","00101101")]==[(2,2,2,2),(3,1,1,3)]
    # Use the named ADD law and its published colour preparation.
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"R141_R148_MODEL/code"))
    from r130_reference import named, forward
    trajectories={}
    for w in ("010111","011011"):
        x=named(tuple(int(v)+1 for v in w))
        lengths=[len(x)]
        for _ in range(4):
            x=forward(x,(1,)); lengths.append(len(x))
        trajectories[w]=lengths
    assert list(trajectories.values())==[[6,4,6,8,9],[6,4,6,8,10]]
    return {"rules":{"232":"majority","90":"left XOR right","110":"Wolfram 110"},
            "measure":"uniform labelled words","tables":tables,"gap_pair_orbits":witness,
            "rule110_first_reflection_witness_n_ge_4":reflection,"C1_lengths":trajectories}


if __name__=="__main__":
    print(json.dumps(main(),indent=2))
