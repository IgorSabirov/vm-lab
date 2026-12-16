"""Finite dictionary of R131. Python >= 3.10, no dependencies. See README.md."""
from collections import Counter
import csv
from fractions import Fraction as Fr
from hashlib import sha1
from itertools import combinations, product
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
RAW = ROOT / 'raw'
if not __debug__:
    raise SystemExit('Run without -O')
for src in json.loads((ROOT/'sources.json').read_text()):
    data = (RAW/src['file']).read_bytes()
    assert sha1(b'blob %d\0' % len(data)+data).hexdigest() == src['blob']
reference = (RAW/'arrighi_open_escape_results.json').read_bytes()
A, B = [json.loads(reference)['words'][k] for k in ('A','B')]


def rot(w, k):
    return w[k:]+w[:k]


def all_cuts(w):
    return [rot(w, k) for k in range(24)]


def hist(w, k):
    return Counter(v[:k] for v in all_cuts(w))


def chars(w, offsets):
    return sum((-1)**sum(v[j]=='2' for j in offsets) for v in all_cuts(w))


def profile(w):
    return tuple(chars(w, (0, k)) for k in range(1,13))


def triple(w):
    # All rooted oriented 3-point counts of 1,1,1. Lower orders give all other labels.
    return tuple(sum(v[0]==v[i]==v[j]=='1' for v in all_cuts(w))
                 for i,j in combinations(range(1,24),2))


def pq(w):
    x,y = chars(w,(0,1,2,3)), chars(w,(0,1,2,7))
    assert abs(x)==abs(y)==8
    return x//8,y//8


def dictionary():
    target = profile(A)
    assert target[-1] == -24
    # C(12)=-24 forces opposite letters on diametrically opposed sites.
    # A packed-word XOR/bit count search, then check every survivor directly.
    mask = (1<<24)-1
    found = []
    for h in range(4096):
        w = (h<<12)|(4095^h)
        if all(24-2*(w^(((w<<k)|(w>>(24-k)))&mask)).bit_count()==x
               for k,x in enumerate(target,1)):
            found.append(format(w,'024b').translate(str.maketrans('01','12')))
    assert len(set(found)) == 96
    groups = Counter(min(all_cuts(w)) for w in found)
    assert sorted(groups.values()) == [24]*4
    assert set(groups)=={min(all_cuts(w)) for w in (A,A[::-1],B,B[::-1])}
    assert all(profile(w)==target for w in found)
    assert len({triple(w) for w in groups}) == 1
    sizes = [len({tuple(sorted(hist(w,k).items())) for w in groups}) for k in range(1,9)]
    assert sizes == [1,1,1,2,3,3,3,4]
    assert len({pq(w) for w in found}) == 4
    return groups, sizes


def flip(x):
    return (x & 5)*2+(x & 10)//2


def scatter(board, ring):
    # Independent coordinate implementation of the two collision passes.
    # Board sites use twice the spatial coordinate; neighbors are two units apart.
    right = {2:1,1:9,9:6,6:2,10:5,5:13,13:14,14:10}
    left = {flip(x):flip(y) for x,y in right.items()}
    for rule, shift in [(right,-2),(left,2)]:
        new = board.copy()
        for x,z in board.items():
            neighbor = (x+shift)%48 if ring else x+shift
            if (board.get(neighbor,0)&3)==3:
                new[x] = rule.get(z,z)
        board = new
    return board


def run(w, ring=False):
    board = {2*i:int(z) for i,z in enumerate(w)}
    seen = {}
    t = 0
    left,right,occupation = [],[],[]
    while True:
        if ring:
            assert sum((z&3).bit_count() for z in board.values())==24
            clump = sum(int(bool(z&1) and board.get((x+2)%48,0)&3==3)
                        + int(bool(z&2) and board.get((x-2)%48,0)&3==3)
                        for x,z in board.items())
            assert clump==sum((v>>2).bit_count() for v in board.values())
            occupation.append(sum((v>>2).bit_count() for v in board.values()))
            if t==4:
                return occupation
        key = (t%2,tuple(sorted(board.items())))
        if key in seen:
            assert max(left+right,default=0)<=seen[key]
            return left,right,seen[key],t-seen[key]
        seen[key]=t
        t+=1
        new = {}
        for x,z in scatter(board,ring).items():
            for bit,step in ((1,-1),(2,1),(4,-1),(8,1)):
                if not (z&bit):
                    continue
                dest = (x+step)%48 if ring else x+step
                if ring or 0<=dest<=46:
                    new[dest]=new.get(dest,0)|bit
                elif bit>=4:
                    (left if dest<0 else right).append(t)
        board=new


def observations(w):
    events = [run(v) for v in all_cuts(w)]
    return dict(left=sum(len(r[0]) for r in events), right=sum(len(r[1]) for r in events),
                early=sum(t<=31 for r in events for t in r[0]+r[1]), closed=run(w,True))


def mechanical():
    with (RAW/'cuts.csv').open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows)==1152
    table = {}
    for mode in ('one_period','final_settled'):
        g = {}
        counts = Counter()
        for r in rows:
            if r['readout']!=mode:
                continue
            w = {'A':A,'B':B}[r['word']]
            x = r['input']
            assert x == rot(w,int(r['cut']))[:4]
            key = (x,int(r['j']))
            v = int(r['output'][-1])
            assert g.setdefault(key,v)==v
            counts[r['word']] += v
        assert len(g)==128
        if mode=='one_period':
            assert sum(g.values())==0
        else:
            assert counts=={'A':120,'B':102}
        table[mode] = g
    ha,hb = hist(A,4),hist(B,4)
    output = []
    for s in map(''.join,product('12',repeat=4)):
        parity = (-1)**s.count('2')
        assert ha[s]-hb[s] == parity
        loss = sum(table['final_settled'][s,j] for j in range(8))
        output.append(dict(block=s,N_A=ha[s],N_B=hb[s],parity=parity,late_loss_out_of_8=loss))
    coefficient = Fr(sum(r['parity']*r['late_loss_out_of_8'] for r in output),128)
    assert coefficient==Fr(9,64) and Fr(16,24)*coefficient==Fr(120-102,192)
    return output


def verify():
    output = subprocess.check_output([sys.executable,'-B','arrighi_open_escape.py',
                                     '--reference','arrighi_radiation.py'],cwd=RAW)
    assert json.loads(output)==json.loads(reference)
    for label,w in [('A',A),('B',B)]:
        for i,row in enumerate(json.loads(reference)['runs'][label]):
            assert row['first_site']==i
            assert run(rot(w,i)) == tuple(row[k] for k in ('left_steps','right_steps','cycle_start','period'))
    groups, sizes = dictionary()
    result = []
    for name,w in [('A',A),('revA',A[::-1]),('B',B),('revB',B[::-1])]:
        p,q = pq(w)
        obs = observations(w)
        l,r = obs['left'],obs['right']
        assert l+r==78-2*p and l-r==(12+2*p)*q and obs['early']==49
        assert obs['closed']==[0,0,4,4,7+p]
        assert all(run(x,True)==obs['closed'] and pq(x)==(p,q) for x in all_cuts(w))
        result.append(dict(name=name,word=w,rotations=groups[min(all_cuts(w))],p=p,q=q,
                           Nrad4=obs['closed'][4],left=l,right=r,total=l+r,
                           asymmetry=str(Fr(l-r,l+r)),early_fraction=str(Fr(49,l+r))))
    counter = '111111111221222222222112'
    c = observations(counter)
    assert pq(counter)==pq(A) and profile(counter)!=profile(A)
    assert (c['left'],c['right'])==(31,26)
    assert Fr(19,20)*Fr(5,36)==Fr(19,144)
    return {'classes':result, 'blocks':mechanical(), 'distinct_histogram_counts':sizes,
            'counterexample':dict(word=counter,**c)}


if __name__=='__main__':
    data=verify()
    if len(sys.argv)==2 and sys.argv[1]=='--json':
        print(json.dumps(data,indent=2))
    else:
        assert data==json.loads((ROOT/'results.json').read_text())
        print('PASS: 4096 candidates, 96 words, 4 cyclic classes, 48 original cuts,')
        print('96 open simulations, 16 local responses, 2 readout protocols and a counterexample.')
