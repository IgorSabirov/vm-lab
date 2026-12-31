"""Minimum fixed lag coordinates for selecting the correct colour, on a specified section."""
from functools import lru_cache
from collections import defaultdict, Counter
from pathlib import Path
from itertools import combinations
import csv,sys,json
root=Path(sys.argv[1])/'JointWrites_906'
out=Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).parent
out.mkdir(parents=True,exist_ok=True)
def rows(name):
    with open(root/name) as f: yield from csv.DictReader(f)
def word(s):return bytes(int(x,16) for x in s)
def show(w):return ''.join('%X'%x for x in w)
@lru_cache(None)
def rot(w):return min(w[k:]+w[:k] for k in range(len(w)))
def IQ(w):
    # Positive-time inverse of the negative pre-I step, i.e. I L Q.
    # Q left shift of A, then L, then simultaneous I.
    t=bytes(L[(a&5)|(b&10)] for a,b in zip(w[1:]+w[:1],w))
    if (t[-1],t[0]) in joins:t=t[-1:]+t[:-1]
    z=bytearray();i=0
    while i<len(t):
        ab=tuple(t[i:i+2])
        if ab in joins:z.append(joins[ab]);i+=2
        else:z.extend(splits.get(t[i],(t[i],)));i+=1
    return rot(bytes(z))
joins={(1,2):3,(8,4):12}
splits={v:k for k,v in joins.items()}
L=list(range(16))
for cyc in ((1,4),(2,8),(3,12,15),(6,13,11),(7,9,14)):
    for i,c in enumerate(cyc): L[c]=cyc[(i+1)%len(cyc)]
clean={}
for r in rows('inputs/G3.csv'):
    s=word(r['start'])
    assert set(s)=={0,5,10}
    # L^-1 fixes all three initial symbols, Q^-1 shifts A right.
    x=rot(bytes((a&5)|(b&10) for a,b in zip(s[-1:]+s[:-1],s)))
    if x in clean:continue
    orbit=[x];d=[]
    while True:
        y=IQ(orbit[-1])
        d.append(len(y)-len(orbit[-1]))
        if y==x:break
        orbit.append(y)
        assert len(orbit)<=72
    assert 72%len(orbit)==0
    for j,w in enumerate(orbit):clean[w]=tuple((d[j:]+d[:j])*(72//len(orbit)))
assert len(clean)==31428
data=[]
for i,r in enumerate(rows('allcol/actual_paths.csv'),1):
    if r['dir']!='-1' or int(r['minimum'])<0:continue
    x,y=rot(word(r['preI'])),rot(word(r['other']))
    assert x in clean and x!=y
    data.append((i,x,y,int(r['minimum'])))
assert len(data)==29126
def bits(n):
    while n:
        x=n&-n;yield x.bit_length()-1;n^=x
def support(x,z):
    return sum(1<<j for j,(a,b) in enumerate(zip(clean[x],clean[z])) if a!=b)
def graph(budget,allow):
    labels=defaultdict(dict)
    for i,x,y,n in data:
        if n>budget:continue
        labels[y][x]=i
        if allow and y in clean:labels[y][y]=0
    return labels
def edges(labels):
    req=defaultdict(list)
    for y,g in labels.items():
        for x,z in combinations(sorted(g),2):
            req[support(x,z)].append((y,x,z,g[x],g[z]))
    assert 0 not in req
    return req
def minimal(req):
    m=[]
    for r in sorted(set(req),key=lambda q:(q.bit_count(),q)):
        if not any(r&t==t for t in m):m.append(r)
    return m
def coords(m):return [j+1 for j in bits(m)]
def solve(req,window):
    """Exact minimum by increasing budget, branching on an uncovered pair."""
    if not req:return [],[]
    m=minimal(r&((1<<window)-1) for r in req)
    if 0 in m:return None,[]
    cover=[sum(1<<j for j,r in enumerate(m) if (r>>t)&1) for t in range(window)]
    calls=Counter()
    @lru_cache(None)
    def visit(need,k):
        calls[k]+=1
        if not need:return 0
        if not k:return None
        row=m[(need&-need).bit_length()-1]
        for i in sorted(bits(row),key=lambda j:-(cover[j]&need).bit_count()):
            tail=visit(need&~cover[i],k-1)
            if tail is not None:return tail|(1<<i)
        return None
    pro=[]
    for k in range(window+1):
        chosen=visit((1<<len(m))-1,k)
        pro.append(visit.cache_info().currsize)
        if chosen is not None:
            assert chosen.bit_count()==k and all(chosen & t for t in req)
            visit.cache_clear()
            return coords(chosen),pro
    raise AssertionError('no cover')
def write_csv(name,head,lines):
    with (out/name).open('w',newline='') as fp:
        f=csv.writer(fp,lineterminator='\n');f.writerow(head.split());f.writerows(lines)
if __name__=='__main__':
    tests=[];examples=[];local=[];masks=[];essential=[]
    for b in (2,3,10):
        for a in range(2):
            graph0=graph(b,a);req=edges(graph0)
            groups=sum(len(c)>1 for c in graph0.values())
            pairs=sum(map(len,req.values()))
            print('budget,include_healthy,groups,pairs',b,a,groups,pairs,flush=True)
            for mode,f in [('d',lambda d:d),('move',bool)]:
                z=defaultdict(list)
                for arr in req.values():
                    for y,x,k,i,j in arr:
                        m=sum(1<<l for l,(p,q) in enumerate(zip(clean[x],clean[k])) if f(p)!=f(q))
                        z[m].append((y,x,k,i,j))
                assert 0 not in z
                depth=max(((r&-r).bit_length() for r in z),default=0)
                if z:
                    r=next(r for r in z if (r&-r).bit_length()==depth)
                    y,x,k,i,j=z[r][0]
                    examples.append(dict(budget=b,healthy=a,mode=mode,depth=depth,y=show(y),x=show(x),z=show(k),i=i,j=j,dx=clean[x][:depth],dz=clean[k][:depth],differences=coords(r)))
                for W in (20,36,72):
                    t,proof=solve(z,W)
                    tests.append([b,a,mode,len(graph0),groups,pairs,depth,W,len(t),' '.join(map(str,t)),' '.join(map(str,proof))])
                    if b==10 and a:
                        if W==20:
                            forced=[r for r in z if (r&((1<<W)-1)).bit_count()==1]
                            assert sorted({(r&-r).bit_length() for r in forced})==t
                            for h in t:
                                r=next(r for r in forced if r&((1<<W)-1)==1<<(h-1))
                                y,x,k,i,j=z[r][0]
                                essential.append([mode,h,i,j,show(y),show(x),show(k)])
                        if W==72:
                            for r in sorted(z):masks.append([mode,hex(r),len(z[r]),' '.join(map(str,coords(r)))])
            # Indices may now depend on Y. Only the decision, not an online storage bound.
            adaptive=Counter()
            for y,c in graph0.items():
                if len(c)<2:continue
                t,_=solve([support(x,k) for x,k in combinations(c,2)],72)
                adaptive[len(c),len(t)]+=1
            for (p,q),n in sorted(adaptive.items()):local.append([b,a,p,q,n])
    write_csv('summary.csv','budget healthy readout words conflicts pairs depth horizon minimum lags states_visited_cumulative',tests)
    write_csv('local.csv','budget healthy targets minimum_queries words',local)
    write_csv('supports.csv','readout hexmask pairs lags',masks)
    write_csv('essential20.csv','readout lag i j Y X Z',essential)
    (out/'witnesses.json').write_text(json.dumps(examples,indent=2)+'\n')
