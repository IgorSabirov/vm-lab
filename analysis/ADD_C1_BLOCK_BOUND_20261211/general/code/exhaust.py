"""Exhaust cyclic words, compare predicted events with a direct, labelled evolution."""
from pathlib import Path
import csv, sys, itertools, json, hashlib
from collections import Counter,defaultdict
from bisect import bisect_left,bisect_right
from law import readings,minimum,time_of,witness,block,calendar
root=Path(__file__).resolve().parents[1]
out=Path(sys.argv[1])/'checks'
out.mkdir()
sys.path.insert(0,str(root/'inputs/author'))
import verify

def trace(w,clocks,end,ct,short=True):
    # Numeric labels are initial positions within each species, including zero.
    events=calendar(clocks,end+1)
    labels=verify.labelled(w)
    A={i:i for i,x in enumerate(w) if x&1}
    B={i:i for i,x in enumerate(w) if x&2}
    L=N=len(w)
    gain=0
    hist=defaultdict(list)
    predicted_next={}
    for t in range(end+1):
        if short and t<=N:
            found={(b,a) for a,b in labels if a is not None and b is not None}
            if t<N:
                labels,merges=verify.step(labels)
                assert merges==0
        else:
            found=None
        if t==N:
            assert gain==L-N
        # Coordinate evolution only uses the current simultaneous collision sites.
        common=sorted(A.keys()&B.keys())
        actual={(B[i],A[i]) for i in common}
        if found is not None:
            assert found==actual
        want=events.get(t,[])
        assert len(want)==len(actual) and set(want)==actual,(w,t,want,actual)
        if t<N:
            gain+=len(actual)
        if t==N:
            ct['at_right']+=len(actual)
            ct['at_right_new']+=sum(not hist[pair] for pair in actual)
        for pair in actual:
            h=hist[pair]
            if len(h)>=2:
                assert predicted_next[pair]==t,(w,pair,t,h)
                ct['predictions_from_two_hits']+=1
            h.append(t)
            if len(h)>=2:
                predicted_next[pair]=2*h[-1]-h[-2]+len(clocks)
        ct['states']+=1
        ct['hits']+=len(actual)
        if t<end:
            L+=len(common)
            A={(i+bisect_left(common,i)-1)%L:a for i,a in A.items()}
            B={i+bisect_right(common,i):b for i,b in B.items()}
    assert gain==sum(t<N for t,_,_ in clocks.values())
    return gain

def no_merge(w):
    return not any(x==1 and w[(i+1)%len(w)]==2 for i,x in enumerate(w))

def critical(w):
    # At each a->b cut, traverse the remaining string once, using b,a inside a 3.
    tokens=[(i,bit) for i,x in enumerate(w) for bit in (2,1) if x&bit]
    margin=len(w)
    for j,(i,x) in enumerate(tokens):
        b,k=tokens[(j+1)%len(tokens)]
        if x!=1 or k!=2: continue
        inside=(tokens[j+1:]+tokens[:j])[1:]
        h=cost=0
        for pos,bit in inside:
            if bit==2:h+=1
            else:cost+=h
        gap=(b-i)%len(w) or len(w)
        margin=min(margin,gap-cost)
    return margin

stats=[]
by_pop=defaultdict(Counter)
with (out/'classes.csv').open('w',newline='') as stream:
    writer=csv.writer(stream)
    writer.writerow(['word','p','q','orbit','L','max_first','slack','gain','expected_gain','last_t_checked'])
    for L in range(1,10):
        ct=Counter()
        for w in itertools.product(range(4),repeat=L):
            ct['words']+=1
            if not no_merge(w): continue
            ct['no_merge']+=1
            p=sum(x&1 for x in w)
            q=sum(x>>1 for x in w)
            if p*q==0:
                assert readings(w)=={}
                continue
            ct['two']+=1
            if any(w[i:]+w[:i]<w for i in range(1,L)): continue
            ct['classes']+=1
            multiplicity=next(r for r in range(1,L+1) if w[r:]+w[:r]==w)
            ct['covered']+=multiplicity
            clocks=readings(w)
            assert len(clocks)==p*q
            latest=max(c[0] for c in clocks.values())
            assert L-latest==critical(w),(w,clocks,critical(w))
            horizon=max(time_of(c,2) for c in clocks.values()) if L<=7 else L
            gain=trace(w,clocks,horizon,ct)
            assert (gain==p*q)==(latest<L)
            if gain==p*q:
                assert L>=minimum(p,q)
                ct['saturated']+=multiplicity
                by_pop[p,q,L]['sat']+=multiplicity
            if latest==L:
                ct['zero_margin']+=multiplicity
            if p!=q:
                ct['unequal']+=multiplicity
                if gain==p*q:ct['unequal_sat']+=multiplicity
            by_pop[p,q,L]['all']+=multiplicity
            writer.writerow([''.join(map(str,w)),p,q,multiplicity,L,latest,L-latest,gain,sum(z[0]<L for z in clocks.values()),horizon])
        assert ct['covered']==ct['two'] and ct['words']==4**L
        stats.append(ct)
        print(L,dict(ct),flush=True)
with (out/'populations.csv').open('w',newline='') as f:
    writer=csv.writer(f)
    writer.writerow(['p','q','L','all','saturated','min_L','existence_as_predicted'])
    for (p,q,L),ct in sorted(by_pop.items()):
        yes=bool(ct['sat'])==(L>=minimum(p,q))
        assert yes,(p,q,L,ct)
        writer.writerow([p,q,L,ct['all'],ct['sat'],minimum(p,q),int(yes)])
for L in range(1,10):
    for p,q in itertools.product(range(1,L+1),repeat=2):
        assert bool(by_pop[p,q,L]['sat'])==(L>=minimum(p,q))
built=Counter()
with (out/'constructions.csv').open('w',newline='') as f:
    writer=csv.writer(f)
    writer.writerow(['p','q','extra','word','slack','gain','pq'])
    for p,q,extra in itertools.product(range(1,17),range(1,17),(0,1,7)):
        w=tuple(map(int,witness(p,q,extra)))
        assert len(w)==minimum(p,q)+extra
        clocks=readings(w)
        gain=trace(w,clocks,len(w),built,short=False)
        assert gain==p*q
        writer.writerow([p,q,extra,''.join(map(str,w)),critical(w),gain,p*q])
        built['cases']+=1
total=sum(stats,Counter())
report={'by_L':stats,'total':total,'witnesses':built}
print(json.dumps({'total':total,'witnesses':built},indent=2))
(out/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
