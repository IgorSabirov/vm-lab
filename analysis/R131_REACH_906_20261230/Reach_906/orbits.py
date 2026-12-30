"""B± classical G versus S, named and dense exact cross-check.
Usage: python3 -B orbits.py <Tail_906/Nu_906/rates/ref/echo/base> <output>
No access to BBN, aperture operator or target constraints.
"""
from __future__ import annotations
import csv, hashlib, json, sys
from fractions import Fraction as Fr
from pathlib import Path
from itertools import product
if not __debug__:
    raise RuntimeError("Run without -O")
BASE = Path(sys.argv[1]).resolve()
OUT = Path(sys.argv[2]).resolve()
OUT.mkdir(exist_ok=True, parents=True)
sys.path.insert(0, str(BASE))
import full_ring as F
from color24 import Named, DEN, flags, WORDS
W=WORDS['B']
N=len(W)
assert N==24

def table(file):
    with (BASE/file).open(encoding='utf-8') as f:
        return list(csv.DictReader(f))
ref={(int(r['sign']),r['law'],int(r['step'])-1,int(r['cut'])):int(r['flag'])
     for r in table('out/full_ring.csv') if r['word']=='B'}
orig={(int(r['sign']),int(r['cut'])):Fr(r['pV'])
      for r in table('out/switches.csv') if r['word']=='B'}
def start(p,c):
    u=list(W)
    u[p]=format(int(W[p])*(1,4,5)[c-1],'X')
    return ''.join(u)

def named(word,cut,law,d):
    # The control is the input of the next I operation. For d=-1 it is
    # equivalent to measure its output since I is an involution.
    ring=Named(W,cut)
    names,mask=ring.init
    z=initial=(names,bytes((b&48)|int(v,16) for v,b in zip(word,mask)))
    def go(z,d):
        (item,)=ring.edges24(z,law,d)
        y,amp=item
        assert amp==(DEN,0)
        return y
    answers=[]
    for j in range(9):
        nxt=go(z,d)
        a,b,k=flags((z if d==1 else nxt)[1])
        answers.append(int(k>0))
        assert len(nxt[0])-len(z[0]) == d*(a-b)
        z=nxt
    for _ in range(9):
        z=go(z,-d)
    assert z==initial
    return answers

def trajectory(word,d,law):
    seq=list(F.path(word,d,law,9))
    labs=F.name_list(word)
    res=[]
    for i in range(N):
        ids=(labs+labs)[i:i+4]
        chk=named(word,i,law,d)
        dense=[int(F.flags(step[-1],ids)>0) for step in seq]
        assert dense==chk
        if word==W:
            assert all(ref[d,law,j,i]==a for j,a in enumerate(dense))
        res.append(tuple(dense))
    return tuple(zip(*res))
def dump(name,header,rows):
    with (OUT/(name+'.csv')).open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header);w.writerows(rows)
def xor(u,v):return tuple(x^y for x,y in zip(u,v))
main=[];fixed=[];raw=[];counts={}
keys=['word','sign','port','color','j']
nms=[f'g{i}' for i in range(N)]
for d in [-1,1]:
    seen={}
    for p,c in product(range(N),[1,2,3]):
        w=start(p,c)
        if w not in seen:
            seen[w]=tuple(trajectory(w,d,law) for law in ['G','S'])
        g,s=seen[w]
        ref_s=seen[W][1]
        for j in range(1,9):
            key=('B',d,p,c,j)
            main.append((*key,*xor(g[j],s[j])))
            fixed.append((*key,*xor(g[j],ref_s[j])))
            raw.append((*key,w,*g[j],*s[j]))
        if c==1:
            for i in range(N):
                assert Fr(sum(g[j][i]^s[j][i] for j in range(1,9)),8)==orig[d,i]
    assert len(seen)==49
    rows=[tuple(x[5:])for x in main if x[1]==d and (x[2]==0 or x[3]!=1)]
    assert len(rows)==392
    for label,arr in [('matched',main),('fixed',fixed)]:
        vecs=[r[5:]for r in arr if r[1]==d and (r[2]==0 or r[3]!=1)]
        counts[f'{d}_{label}']=dict(physical=len(vecs),nonzero=sum(any(v) for v in vecs),
             distinct=len(set(vecs)),nonzero_distinct=len({v for v in vecs if any(v)}),
             baseline_g_ones=sum(sum(v)for v in vecs[:8]),max_ones=max(map(sum,vecs)))
assert len(main)==len(raw)==len(fixed)==1152
dump('orbits',keys+nms,main)
dump('fixed_s1',keys+nms,fixed)
dump('flags',keys+['initial']+[f'{law}{i}'for law in 'GS'for i in range(N)],raw)
used=['full_ring.py','dense.py','color24.py','color.py','law.py','arrighi_open_escape.py','out/full_ring.csv','out/switches.csv']
checks=dict(word=W,controls=counts,unique_preparations_each_sign=49,
            named_roundtrips=49*2*2*N,matched_binary_flags_including_j0=49*2*2*N*9,
            archived_flags_including_j0=2*2*N*9,archived_pV=2*N,
            sha256={x:hashlib.sha256((BASE/x).read_bytes()).hexdigest() for x in used})
(OUT/'checks.json').write_text(json.dumps(checks,sort_keys=True,indent=2)+'\n')
print(json.dumps(checks,sort_keys=True,indent=2))
