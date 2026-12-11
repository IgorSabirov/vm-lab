"""Exact incoming and outgoing degrees on the four-site calibration slice, including ambient predecessors."""
import csv
import gzip
import hashlib
import json
from collections import Counter
from itertools import product
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "base"))
import volume as vol
from volume import Ring, blocks, faces, make_ring, placements, transport

TETRA = ((0,0,0), (1,1,0), (1,0,1), (0,1,1))
POLICIES = ("all","height_plus","height_minus","free_plus","free_minus","fixed_plus","fixed_minus")

def dump(path, data):
    (ROOT/path).write_text(json.dumps(data, indent=2, ensure_ascii=False)+"\n")

def dominates(a,b):
    return a!=b and all(x>=y for x,y in zip(a,b))

def face_rank(p):
    return sum(p),p

def describe(ring):
    return dict(sites=ring.sites, named=ring.named)

def options(ring):
    """Evaluate all policies on the *interaction* I. Q is a separate bijection."""
    candidates=list(placements(ring, frozenset(ring.sites), "fcc", False))
    result={p:[] for p in POLICIES}
    result["all"]=candidates
    if not candidates:
        return result
    splits=[]
    merges=[]
    for i,width in blocks(ring):
        p=ring.sites[i]
        end=ring.sites[(i+width)%len(ring.sites)]
        if width==2:
            merges.append((p,end,ring.sites[(i+1)%len(ring.sites)]))
        elif ring.named[i][1] in vol.SPLITS:
            splits.append((p,end,vol.r130.right(ring.named[i][0])))
    splits.sort(key=lambda row:row[0])
    scores=[]
    insertions=[]
    for cand in candidates:
        addr={u:p for (u,_),p in zip(cand.named,cand.sites)}
        new=tuple(addr[child] for _,_,child in splits)
        insertions.append(new)
        scores.append(tuple(map(sum,new)))
    for sign,tag,best in ((1,"plus",max),(-1,"minus",min)):
        oriented=[tuple(sign*h for h in s) for s in scores]
        front=[j for j,s in enumerate(oriented) if not any(dominates(t,s) for t in oriented)]
        result["height_"+tag]=[candidates[j] for j in front]
        # Only ties on the Pareto frontier use the fixed lattice frame.
        winning=best(front,key=lambda j:tuple(map(face_rank,insertions[j])))
        result["free_"+tag]=[candidates[winning]]
        if all(best(faces(p,q,"fcc"),key=face_rank)==old for p,q,old in merges):
            static=tuple(best(faces(p,q,"fcc"),key=face_rank) for p,q,_ in splits)
            result["fixed_"+tag]=[cand for j,cand in enumerate(candidates) if insertions[j]==static]
    return result

def evaluate(ring):
    """Test reverse membership by replaying every eligible predecessor through its actual policy."""
    forward=options(ring)
    incoming={p:[] for p in POLICIES}
    key=ring.key()
    for candidate in forward["all"]:
        back=options(candidate)
        for policy,choices in back.items():
            if any(a.key()==key for a in choices):
                incoming[policy].append(candidate)
    return forward,incoming

def main():
    assert hashlib.sha256((ROOT/"base/r130_reference.py").read_bytes()).hexdigest()=="d46a47443e610ffe42a0160aaae0487e6c0a9be9e6b96bf72ce39962cf7cf9a1"
    stats={p:{"out":Counter(),"in":Counter(),"both":Counter()} for p in POLICIES}
    examples={}
    with gzip.open(ROOT/"degrees.csv.gz","wt",newline="") as f:
        w=csv.writer(f)
        w.writerow(["word_hex"]+[p+"_"+d for p in POLICIES for d in ("out","in")])
        for word in product(range(16),repeat=4):
            ring=make_ring(word,TETRA,0)
            pulled=transport(ring,0,True)
            forward=options(ring)
            incoming=evaluate(pulled)[1]
            values=[]
            for p in POLICIES:
                out,inc=len(forward[p]),len(incoming[p])
                stats[p]["out"][out]+=1
                stats[p]["in"][inc]+=1
                stats[p]["both"][f"{int(out>0)}{int(inc>0)}"]+=1
                values.extend([out,inc])
                if p=="free_plus" and (inc>1 or inc==0 or out==0):
                    name="no_out" if out==0 else "no_in" if inc==0 else "collision"
                    if name not in examples:
                        pre=evaluate(pulled)[1][p]
                        for old in pre:
                            (mid,)=options(old)[p]
                            assert transport(mid,1).key()==ring.key()
                        examples[name]=dict(target=describe(ring), predecessors=[describe(s) for s in pre],outgoing=out,incoming=inc)
            w.writerow(["".join(format(x,"x") for x in word),*values])
    dump("degrees_summary.json",stats)
    dump("witnesses.json",examples)
    print(json.dumps(stats,indent=1))
if __name__=="__main__":
    main()
