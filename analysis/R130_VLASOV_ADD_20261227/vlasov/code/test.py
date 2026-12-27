"""Pure Python. From package root: python3 -B code/test.py NEW_OUTPUT_DIR"""
import csv, sys, json
from fractions import Fraction as F
from pathlib import Path
from itertools import product
from collections import Counter
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'inputs'))
import r130_reference as ref
out=Path(sys.argv[1]); out.mkdir(exist_ok=True,parents=True)
results={}
def save(name,rows):
    with (out/name).open("w",encoding="utf-8",newline="") as h:
        csv.writer(h,lineterminator='\n').writerows(rows)
def basis(rows):
    # Independent input rows by rational elimination, no threshold.
    piv={}; keep=[]
    for row in rows:
        v=list(map(F,row))
        for i in sorted(piv):
            if v[i]: v=[a-v[i]*b for a,b in zip(v,piv[i])]
        i=next((i for i,b in enumerate(v) if b),None)
        if i is not None:
            piv[i]=[a/v[i] for a in v]; keep.append(row)
    return keep
def cyclic(w):
    return min(w[i:]+w[:i] for i in range(len(w)))
def hexword(w):
    return ''.join(format(i,'X') for i in w)
def step(w,c):
    # A merge is emitted by its right child. Crossing the cut can rotate the result.
    u=[]
    for i,s in enumerate(w):
        l,r=w[i-1],w[(i+1)%len(w)]
        if s==3: u.extend((1,2))
        elif c==2 and s==12: u.extend((8,4))
        elif (s,r)==(1,2) or (c==2 and (s,r)==(8,4)): continue
        elif (l,s)==(1,2): u.append(3)
        elif c==2 and (l,s)==(8,4): u.append(12)
        else: u.append(s)
    return tuple((s&10) + (r&5) for s,r in zip(u,u[1:]+u[:1]))
def charges(w,c):
    return tuple(sum((s&bit)==bit for s in w) for bit in (1,2,4,8,5,10)[:2 if c==1 else 6])
def check_add():
    for c,eps in [(1,(1,)),(2,(1,-1))]:
        k=4**c; rows=set(); data=[['input','output','reference','same_up_to_rotation','charges_before','charges_after']]
        for w in product(range(k),repeat=3):
            z=step(w,c)
            refz=ref.word(ref.forward(ref.named(w),eps))
            ok=cyclic(z)==cyclic(refz)
            assert ok and charges(z,c)==charges(w,c)
            data.append((hexword(w),hexword(z),hexword(refz),int(ok),charges(w,c),charges(z,c)))
            rows.add(tuple(z.count(i)-w.count(i) for i in range(1,k)))
        b=basis(sorted(rows))
        assert len(data)-1==k**3 and len(b)==(1 if c==1 else 9)
        name='C'+str(c); results[name]=[k**3,len(b),k-1-len(b)]
        save(name+'_triples.csv',data); save(name+'_basis.csv',b)
    data=[['seed','step','masks_reference','masks_direct','N','charges','named_equal_seed']]
    for seed in ['906','096','50A']:
        w=tuple(int(x,16) for x in seed)
        origin=x=ref.named(w)
        for t in range(5):
            assert cyclic(w)==cyclic(ref.word(x))
            data.append((seed,t,hexword(ref.word(x)),hexword(w),len(w),charges(w,2),int(ref.equal(x,origin))))
            if t==2: assert len(w)==(4 if seed=='096' else 3)
            if seed=='906': assert ref.equal(x,origin)==(t in (0,4))
            w=step(w,2); x=ref.forward(x,(1,-1))
    save('masks.csv',data)
    assert Counter('906')==Counter('096')
    assert charges((9,0,6),2)==charges((0,9,6),2)==(1,1,1,1,0,0)
    assert charges((5,0,10),2)==(1,1,1,1,1,1)
def histogram(a,b):
    j=(a&b).bit_count()
    return (a.bit_count()-j,b.bit_count()-j,j)
def test_torus():
    table=[['rule','delta10','delta01','delta11','multiplicity']]
    ds=[(1,0),(-1,0),(0,1),(0,-1)]
    for rule in (1,2):
        lut=[]
        for state in range(512):
            total=0
            for x,y in product(range(3),repeat=2):
                def bit(i,j): return (state >> (3*((i+x)%3)+(j+y)%3))&1
                nc=sum(bit(i,j) for i,j in product((-1,1),repeat=2))
                ne=sum(bit(i,j) for i,j in ds)
                if not nc and 1<=ne<=rule: total|=1<<(3*x+y)
            lut.append(total)
        d=Counter()
        for a,b in product(range(512),repeat=2):
            u,v=b,a^lut[b]
            assert (v^lut[u],u)==(a,b)
            d[tuple(j-i for i,j in zip(histogram(a,b),histogram(u,v)))]+=1
        for row,count in sorted(d.items()): table.append((rule,*row,count))
        piv=basis(sorted(d));assert len(piv)==3 and sum(d.values())==4**9
        label='V'+('1' if rule==1 else '12');results[label]=[sum(d.values()),len(piv),3-len(piv)]
        save(label+'_basis.csv',piv)
    save('torus_changes.csv',table)
def next_pair(a,b,L=None,rule=1):
    # Sparse, infinite y axis, optional horizontal period. Full 2D update.
    side=Counter(); diag=set()
    for x,y in b:
        for i,j in product((-1,0,1),repeat=2):
            key=((x+i)%L if L else x+i,y+j)
            if i*j: diag.add(key)
            elif i or j: side[key]+=1
    return b, a^{p for p,n in side.items() if p not in diag and n<=rule}
def signal(t,L,flip):
    a=set();b=set()
    for y,size in [(0,3+flip),(3,4-flip)]:
        for j in range(size):
            pos=((t+j)%L if L else t+j,y)
            if j<size-1: a.add(pos)
            if j: b.add(pos)
    return a,b
def detector(v):
    a,b=v
    return int((0,0) in a)+2*int((0,0) in b)
def check_signals():
    table=[['t','paper','computed']]
    v=set(),{(0,0)}
    for i,known in enumerate([1,5,9,21,25,29,41,85,89,61,65,109,121,125,169,341]):
        count=len(v[0]|v[1]); assert count==known
        table.append((i,known,count));v=next_pair(*v)
    save('paper_table7.csv',table)
    traces=[['L','t','A','B','n10','n01','n11']]; first=[]
    for L in [None,*range(6,129)]:
        pairs=[signal(0,L,f) for f in (0,1)]
        for _ in range(4):
            pairs=[next_pair(b,a,L)[::-1] for a,b in pairs]
        diffs=[]
        for t in range(-4,(L or 256)+2):
            for f,(a,b) in enumerate(pairs):
                assert (a,b)==signal(t,L,f)
                assert (len(a-b),len(b-a),len(a&b))==(2,2,3)
            x,y=map(detector,pairs)
            if t==-2: assert (x,y)==(2,3)
            if t==0: assert x==y==1
            if t>0 and x!=y: diffs.append(t)
            traces.append((L or 'infinite',t,x,y,2,2,3))
            pairs=[next_pair(a,b,L) for a,b in pairs]
        if L: assert diffs[0]==L-3;first.append((L,diffs[0],L-3))
        else: assert not diffs
    save('signals.csv',traces);save('return.csv',[('L','measured','predicted')]+first)
    results['periods_checked']=len(first)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Use Python without -O')
    check_add(); test_torus(); check_signals()
    print(json.dumps(results,indent=2,sort_keys=True))
