"""Finite tests and digest of the historical Parts projection."""
import csv
import hashlib
from itertools import product
from pathlib import Path
from .kernel import Engine, WORDS, rule, canonical, inv
from .lower import out

INPUTS=Path(__file__).with_name("inputs")

def local():
    valid=[m for m in range(64) if (not m&16 or m&5) and (not m&32 or m&10)]
    assert len(valid)==49
    trials=0
    for kind,s in product(("S","G","solo","minus","plus"),(1,-1)):
        rows={m:dict(rule(m,kind,s)) for m in valid}
        for m,row in rows.items():
            for y,v in row.items():
                assert y in valid and dict(rule(y,kind,-s))[m]==v.conjugate()
            for u,other in rows.items():
                assert sum(a.conjugate()*other.get(y,0) for y,a in row.items())==int(m==u)
                trials+=1
    return trials

def classical():
    short=long=trials=0
    for size in range(1,5):
        h=Engine("0"*size)
        for word in product(range(16),repeat=size):
            z=(tuple(range(size)),bytes(word),bytes(size))
            for s in (-1,1):
                y,event=h.classical(z,s)
                assert canonical(*h.classical(y,-s)[0])==z
            ctrl=h.classical(z,1,"S")[0]
            diff=len(h.classical(y,1)[0][0])-len(h.classical(ctrl,1)[0][0])
            short+=diff<0
            long+=diff>0
            trials+=1
    assert (trials,short+long)==(69904,31875)
    return dict(words=trials,shorter=short,longer=long)

def twolines():
    """Both orders for all pairs of joint cells, including cyclic mergers."""
    h=Engine("00")
    count=0
    for a,b in product(range(256),repeat=2):
        z=((0,1),bytes((a&15,b&15)),bytes((a>>4,b>>4)))
        for s in (-1,1):
            y,event=h.classical(z,s)
            assert canonical(*h.classical(y,-s)[0])==z
            assert inv(y[2])[:2]==inv(z[2])[:2]
            count+=1
    return count

def c1():
    with (INPUTS/"C1.csv").open() as f:
        ref={(r["word"],int(r["sign"]),int(r["j"])):int(r["u_after"]) for r in csv.DictReader(f)}
    assert len(ref)==36
    results={}
    for word,s in product("AB",(1,-1)):
        h=Engine(WORDS[word])
        for kind in ("C1","S","G"):
            z=h.init()
            for j in range(9):
                z,ev=h.classical(z,s,kind)
                if kind=="C1":assert len(z[0])==ref[word,s,j]
            results[f"{word}{s:+d}_{kind}"]=len(z[0])
    return results

def digest(file):
    import pandas as pd
    import numpy as np
    keys="word sign cut lower vq wr j field".split()
    data=pd.read_csv(file,dtype={"lower":str},float_precision="round_trip")
    assert not data.duplicated(keys).any()
    data=data.sort_values(keys)
    # Stable 1e-9 grid with an offset to avoid dyadic midpoint ties.
    raw=data[keys].to_csv(index=False,lineterminator="\n").encode()
    cols=data.drop(columns=keys)
    assert np.isfinite(cols.values).all()
    raw+=(",".join(cols.columns)+"\n").encode()
    raw+=np.floor(cols.values*1e9+.412357).astype("<i8").tobytes()
    return dict(rows=len(data),digest=hashlib.sha256(raw).hexdigest())

def regress(dest):
    import json
    want=json.loads((INPUTS/"parts.json").read_text())
    actual={n:digest(Path(dest)/n) for n in want}
    assert actual==want,(actual,want)
    return actual

def verify():
    return dict(orthogonality=local(),classical=classical(),joint_rays=twolines(),bridge=c1())
