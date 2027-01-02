"""Verify the frozen sources and cross-check 906.3 via the unchanged public API."""
import hashlib
import json
import random
import sys
from pathlib import Path
import core

here=Path(__file__).resolve().parent
repo=here.parents[1]
sys.path.insert(0,str(repo))
from hybrid906 import deterministic, VERSION

def blob(p):
    data=p.read_bytes()
    return hashlib.sha1(f"blob {len(data)}\0".encode()+data).hexdigest()

def verify():
    sources=json.loads((here/"sources.json").read_text())
    hist=sources["mechanisms_oldest_first"]
    assert hist[-1]["sha"]==sources["mechanisms_tip"] and hist[0]["parent"]==sources["common_base"]
    assert all(c["parent"]==p["sha"] for p,c in zip(hist,hist[1:]))
    for name,sha in sources["mechanism_blobs"].items():
        if name not in sources["revised_paths"]:assert blob(here/name)==sha,name
    for name,sha in sources["now_blobs"].items():
        local=here/"second"/name
        assert blob(local)==sha
        assert local.read_bytes()==(repo/"analysis/R130_NOW_906_20270102/Now906"/name).read_bytes()
    assert (here/"third/third.py").read_bytes()==(here/"fourth/third.py").read_bytes()
    assert (here/"third/third.log").read_bytes()==(here/"fourth/third.log").read_bytes()
    print("Lineage, unchanged sources and matching Now906 copies OK")

def key(b,w):
    return bytes(x+16*y for x,y in zip(b,w,strict=True))

def cross():
    rng=random.Random(906)
    total=0
    for n in (2,3,4,5,6,8,9,12,13,14,18,31):
        for trial in range(32):
            top="".join(rng.choices("0123456789ABCDEF",k=n))
            bottom="".join(rng.choices("0123456789ABCDEF" if trial%2 else "000000000003",k=n))
            for law in "SG":
                for sign in (1,-1):
                    b,w=map(core.parse,(top,bottom))
                    for f in deterministic(top,bottom,sign,4,law):
                        b,w=core.step(b,w,sign,law)
                        x,y=key(b,w),key(core.parse(f["upper"]),core.parse(f["lower"]))
                        assert len(x)==len(y) and x in y+y,(top,bottom,law,sign,f)
                        total+=1
    assert total==6144
    print(VERSION,total,"two-row snapshots agree up to joint rotation")

if __name__=="__main__":
    if not __debug__: sys.exit("Run without -O")
    verify()
    cross()
