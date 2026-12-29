"""Enumerate all possible pairs. Native rule signatures, no intermediate measurements."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations,product
from collections import Counter
import sys,csv,hashlib
root=Path(__file__).resolve().parent
sys.path[:0]=[str(root/'engine'),str(root/'alt')]
from blocks import Kernel,E,O,norm,rot,save,check_local,mul,add,conj
import internal as m
r=m.r
if not __debug__:raise RuntimeError('Require assertions enabled')
H=10
W=[''.join((a,'0',b)) for a,b in product('3679BCDEF',repeat=2)]
assert len(W)==81 and all(r.counts(r.initial(w))==(2,2)for w in W)
pairs=list(combinations(range(len(W)),2))
focus=(W.index('906'),W.index('D06'))
tags=['basis','I','types','counts','L_in','L_out','bridge','gates']
def sig(R,z,d):
    # All rule activations. Join gets same site as the inverse split.
    pre=z if d>0 else R.geom(z)
    ev=[]
    for j,(u,c) in enumerate(pre):
        v,b=pre[(j+1)%len(pre)]
        if c in (3,12):ev.append((1,c,u))
        if (c,b) in ((1,2),(8,4)):ev.append((-1,c+b,R.join(u,v)))
    return tuple(sorted(ev))
def L(z):return tuple(sorted((u,c)for u,c in z if c&5 and c&10))
def feature(R,z,d):
    events=sig(R,z,d)
    # Deterministic segment between successive colour layers.
    # Ports with both occupied are the full set of L interactions.
    sides=(L(z),L(R.move(R.geom(z),1)))
    return (events,tuple(e[:2]for e in events),
            (sum(e[0]==1 for e in events),sum(e[0]==-1 for e in events)),
            sides+(events,),tuple(e[0] for e in events))
def tv(x,y):
    s=sum(x.values());assert s==sum(y.values())
    return F(sum(abs(x.get(k,0)-y.get(k,0))for k in x.keys()|y.keys()),2*s)
def partition(Fs):
    classes={};return [classes.setdefault(frozenset(p.items()),i) for i,p in enumerate(Fs)]
def dot(P,Q):
    t=O
    for z in P.keys()&Q.keys():t=add(t,mul(conj(P[z]),Q[z]))
    return t
def summary(out):
    check_local()
    A=[];B=[];C=[];D=[];P=[];T=[];Edata=[]
    for law,d in product(('G','joint','plus','minus'),(1,-1)):
        K=Kernel(3,1,law);R=K.R
        Vs=[{K.name(w):E}for w in W]
        known={key:[0]*len(pairs)for key in tags}
        for j in range(1,H+1):
            past=Vs;Vs=[K.power(v,d)for v in past];K.edges.clear()
            scale=256**j
            assert all(sum(map(norm,v.values()))==scale for v in Vs)
            assert dot(Vs[focus[0]],Vs[focus[1]])==O
            # I in forward step is on the old basis distribution. I in reverse is recovered
            # from its output. L_in and L_out are separate marginals, not joint observations.
            rows={k:[] for k in tags}
            memo={}
            for a,b in zip(past,Vs):
                f=a if d>0 else b
                rows['basis'].append({z:norm(am)for z,am in b.items()})
                rows['L_in'].append(Counter());rows['L_out'].append(Counter())
                vals=[Counter()for _ in range(5)]
                for z,am in f.items():
                    if z not in memo:memo[z]=feature(R,z,d)
                    e,t,c,br,g=memo[z];mass=norm(am)
                    for ag,key in zip(vals,(e,t,c,br,g)):ag[key]+=mass
                    rows['L_in' if d>0 else 'L_out'][-1][br[1]]+=mass
                for z,am in (b if d>0 else a).items(): rows['L_out'if d>0 else 'L_in'][-1][L(z)]+=norm(am)
                for ag,key in zip(vals,('I','types','counts','bridge','gates')):rows[key].append(ag)
            # Exact comparison of named basis probabilities with equality via dictionary keys.
            tvs=[]
            for key in tags:
                labels=partition(rows[key]);tvs.append(tv(*(rows[key][x]for x in focus)))
                for pos,(a,b) in enumerate(pairs):
                    known[key][pos]|=(labels[a]!=labels[b])<<(j-1)
                C.append([law,d*j,key,len(set(labels)),sum(labels[a]==labels[b]for a,b in pairs)])
            A.append([law,d*j,*tvs])
            print('scan',law,d*j,'terms',sum(map(len,Vs)),*[str(x)for x in tvs],flush=True)
        for pos,(a,b) in enumerate(pairs):
            vals=[''.join(str((known[k][pos]>>j)&1)for j in range(H))for k in tags]
            B.append([law,d,W[a],W[b],*vals])
            for j in range(H):
                if vals[0][j]=='1':continue
                # A phase-only pair. Verify every step of the difference and return.
                for k,key in enumerate(tags):
                    if vals[k][j]!='0':continue
                    t=vals[k].find('1',j+1)
                    if t==-1:continue
                    u=vals[k].find('0',t+1)
                    v=vals[k].find('1',u+1)if u>=0 else -1
                    P.append([law,d,W[a],W[b],key,j+1,t+1,''if u<0 else u+1,''if v<0 else v+1])
        for k in tags:
            hits=[line for line in P if line[0:2]==[law,d] and line[4]==k]
            count=lambda j:len(set(tuple(q[2:4])for q in hits if q[j]!=''))
            n=sum(known['basis'][i]!=(1<<H)-1 for i in range(len(pairs)))
            D.append([law,d,k,n,*map(count,[6,7,8])])
    save(out/'pair_signatures.csv','law d a b '+' '.join(tags),B)
    save(out/'focus.csv','law t '+' '.join(tags),A)
    save(out/'classes.csv','law t feature classes equal_pairs',C)
    save(out/'phase_paths.csv','law d a b feature hidden on off again',P)
    save(out/'tallies.csv','law d feature phase_on_any_slice on off again',D)
if __name__=='__main__':
    out=Path(sys.argv[1])
    out.mkdir(exist_ok=True)
    summary(out)
