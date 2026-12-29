"""Run in Python 3.10+, no dependencies. Data from Bridge_906/data/single_starts.csv.
R130 forward protocol B+ and the two J-related Vlasov histories from Aim_906
(gate_rho/data/fixed_hits.csv row with id=2, mode=2, reader=3, first=35).
This uses an externally selected launch table, address and timing.
"""
from pathlib import Path
from collections import Counter,defaultdict
import csv, json
root = Path(__file__).resolve().parent
with (root/'single_starts.csv').open() as f:
    starts={r['Z']:int(r['class']) for r in csv.DictReader(f)}

def rot(w):
    return min(w[k:]+w[:k] for k in range(len(w)))

def K(w):
    def k(u,v,c):
        x,y = u&c,v&c
        return (x!=0)+2*(x==c)+4*((x,y)==((1,2) if c==3 else (8,4)))
    return rot(bytes(k(a,b,3)+8*k(a,b,12) for a,b in zip(w,w[1:]+w[:1])))

def charge(w):
    return tuple(sum((x & m)==m for x in w) for m in (5,10))

def F(w):
    v=bytearray()
    for i,s in enumerate(w):
        if (w[i-1],s) in [(1,2),(8,4)]:continue
        t=w[(i+1)%len(w)]
        if (s,t) in [(1,2),(8,4)]:v.append(s+t)
        elif s==3:v.extend([1,2])
        elif s==12:v.extend([8,4])
        else:v.append(s)
    return bytes((a&10)+(b&5) for a,b in zip(v,v[1:]+v[:1]))

def field(color_word,sign):
    # Use the unshifted seed origin. The observation is modulo 32.
    seed='uv0101000122'.replace('u',color_word[0]).replace('v',color_word[1])
    cells=[((k%4,k//4),int(c)) for k,c in enumerate(seed)]
    planes=tuple({pos for pos,c in cells if c&m} for m in [1,2])
    p,x=planes[::sign]
    def neighbors(field):
        return {(a,b) for a in range(32) for b in range(32)
                if sum(((a+i)%32,(b+j)%32) in field for i,j in [(0,1),(0,-1),(1,0),(-1,0)]) in (1,2)
                and not any(((a+i)%32,(b+j)%32) in field for i in (-1,1) for j in (-1,1))}
    vals=[]
    for t in range(1,42):
        if sign==1:p,x=x,p^neighbors(x)
        else:p,x=x^neighbors(p),p
        if t>=35:
            z=(17,-13%32)
            vals.append(int(z in p)+2*int(z in x))
    return vals

def messages():
    msgs=[]
    for s in [1,-1]:
        fields=[field(code,s) for code in ('12','22','21','11')]
        msg=[''.join(str(int(z in (1,2))) for z in w) for w in fields]
        assert not any(3 in w for w in fields)
        msgs.append(msg)
    assert msgs[0]==msgs[1]==['0011000','0110000','1000011','1100000']
    return msgs[0]

def graph_check(adj):
    colors={}
    hist=Counter()
    for r in adj:
        if r in colors:continue
        todo=[r];colors[r]=0
        for v in todo:
            for w in adj[v]:
                if w not in colors:todo.append(w);colors[w]=1-colors[v]
                assert colors[w]!=colors[v]
        hist[len(todo)]+=1
    return dict(vertices=len(colors),edges=sum(map(len,adj.values()))//2,components=sum(hist.values()),histogram=hist)

def main():
    msg=messages()
    book={};prev={};current=defaultdict(list)
    eq=0
    for z,c in starts.items():
        w=bytes.fromhex(''.join('0'+ch for ch in z));q=charge(w);p=K(w)
        assert book.setdefault((p,q),c)==c
        for t in range(8):
            w=F(w);k=K(w)
            assert charge(w)==q
            value=msg[c][t] if t<7 else None
            if p in prev:
                eq+=1
                assert t<7 and prev[p]==value
            else:prev[p]=value
            current[k,q].append((z,t+1,p,value))
            p=k
    adj=defaultdict(set)
    dist=Counter()
    for (k,q),rows in current.items():
        if len(rows)==1:continue
        assert len(rows)==2
        a,b=rows
        assert a[3]!=b[3] and None not in (a[3],b[3])
        adj[a[2]].add(b[2]);adj[b[2]].add(a[2])
        dist[q]+=1
    assert len(starts)==12630 and len(book)==11270 and eq==8581
    assert sum(dist.values())==334 and dist[(0,0)]==14
    g=graph_check(adj)
    assert (g['vertices'],g['components'])==(636,302)
    print(json.dumps(dict(starts=len(starts),classes=len(book),equalities=eq,conflict_pairs=sum(dist.values()),
                    zero_neutral_pairs=dist[(0,0)],graph=g,active_only_words_both_directions=msg),indent=2))
if __name__=='__main__':
    main()
