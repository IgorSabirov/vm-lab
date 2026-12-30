"""Static mask tests. No initial states, trajectory evolution or MD access."""
from collections import Counter
from itertools import product
from pathlib import Path
import csv

HERE = Path(__file__).resolve().parent
A = (0, 1, 4, 5)
C = (0, 2, 3, 1)
CI = (0, 3, 1, 2)
T = (0, 2, 1, 3)
def mask(a,b):
    return A[a] + 2*A[b]

def plus(a,b):
    f = C if a*b else T
    return mask(f[a],f[b])

def local(sign,x,y,p,q):
    # Left and right variable colours x,y. Neighbour colours p,q at transport.
    if sign>0:
        return plus(x,p),plus(q,y)
    return mask(p,CI[x]),mask(CI[y],q)

def split(x):
    return x in (3,12)

def merge(x,y):
    return (x,y) in ((1,2),(8,4))

def swap(x):
    return ((x&5)<<1)+((x&10)>>1) if x&5 and x&10 else x

def check_masks():
    for u,v in product(range(16),repeat=2):
        assert split(u)==split(swap(u))
        assert merge(u,v)==merge(swap(u),swap(v))
    for s in (1,-1):
        gaps=Counter()
        for x,y,p,q,l,r in product(range(1,4),range(1,4),range(4),range(4),range(16),range(16)):
            if x==y:continue
            def flux(a,b):
                u,v=local(s,a,b,p,q)
                assert not merge(u,v)
                return split(u)+split(v)-merge(l,u)-merge(v,r)
            gaps[flux(x,y)-flux(y,x)]+=1
        assert sum(gaps.values())==24576 and set(gaps)==set(range(-2,3))
        print('sign',s,'algebraic cases',dict(sorted(gaps.items())))
    assert local(1,3,1,3,2)==(3,13) and local(1,1,3,3,2)==(6,7)
    assert local(-1,1,3,1,2)==(11,12) and local(-1,3,1,1,2)==(9,13)

def counts(z):
    return sum(map(split,z)),sum(merge(x,y) for x,y in zip(z,z[1:]+z[:1]))

def forward_counts(z):
    # Compute only the local stencil counts for the second I. Rotation is immaterial.
    material=[]
    for i,x in enumerate(z):
        y=z[(i+1)%len(z)]
        if split(x):material.extend((1,2) if x==3 else (8,4))
        elif merge(x,y):material.append(x+y)
        elif not merge(z[i-1],x):material.append(x)
    return counts([plus(A.index(y&5),A.index((x&10)>>1))
                   for x,y in zip(material,material[1:]+material[:1])])

def historical():
    out=[]
    for rate,sign in product((1024,2048),(1,-1)):
        filename=f'pairs_{rate}_{"pos" if sign>0 else "neg"}.csv'
        stat=Counter()
        with (HERE.parent/'lag'/'data'/filename).open() as f:
            for r in csv.DictReader(f):
                if r['pattern'] not in ('7BC','46980') or not r['k_word']:continue
                lead=2 if sign>0 else 0
                if int(r['k_word'])+lead>16:continue
                def measure(word):
                    z=[int(c,16) for c in word]
                    return forward_counts(z) if sign>0 else counts(z)[::-1]
                ds,dm=(x-y for x,y in zip(measure(r['both_word']),measure(r['sham_word'])))
                assert (ds!=dm)==(r['delta']==str(lead))
                if ds!=dm:assert ds-dm==int(r['both_length'])-int(r['sham_length'])
                assert abs(ds-dm)<=2
                category=('same_counts' if ds==dm==0 else 'cancel' if ds==dm else
                          'splits_only' if not dm else 'merges_only' if not ds else 'reinforce')
                if category=='reinforce':assert ds*dm<0
                stat[category]+=1
        out.append([rate,sign,lead,sum(stat.values())]+[stat[k] for k in
                    ('same_counts','cancel','splits_only','merges_only','reinforce')])
    with (HERE/'counts.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('rate sign lag eligible same_counts cancel splits_only merges_only reinforce'.split())
        w.writerows(out)

if __name__=='__main__':
    assert __debug__
    check_masks()
    historical()
