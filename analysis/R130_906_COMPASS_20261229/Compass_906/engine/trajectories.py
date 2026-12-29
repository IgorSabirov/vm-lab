"""Complete named hybrid with passive carrier labels. Python 3.10+.
Carrier order is initial vertex order, A then B. Route adapted from SU3_906/ring/run.py.
"""
from collections import Counter
from itertools import combinations,permutations,product
from pathlib import Path
import csv,json,sys
import Hybrid_906 as r
EPS = (1, -1)
MASK = (5, 10)
AB = ((0, 1, 4, 5), (0, 2, 8, 10))
T = tuple(tuple(ab.index(c & mask) for c in range(16)) for ab, mask in zip(AB, MASK))
SPLIT = {3:(1,2), 12:(8,4)}
MERGE = {p:c for c,p in SPLIT.items()}


def check_names(x, y):
    # Avoid hashing all subtrees of long-lived vertex names
    assert len(x)==len(y)
    k = y.index(x[0])
    assert x==y[k:]+y[:k]


def I_route(x, src, cnt):
    # src is the initial vertex index for each port. -1 is an empty port.
    w = r.word(x)
    n = len(w)
    outgoing = r.interact(x, EPS)
    starts = {i for i in range(n) if (w[i],w[(i+1)%n]) in MERGE}
    ends = {(i+1)%n for i in starts}
    i = next(j for j in range(n) if j not in ends)
    route = []
    for j in range(i, i+n):
        k = j % n
        if k in ends:
            continue
        if k in starts:
            a,b = src[k],src[(k+1)%n]
            assert all((l<0) != (m<0) for l,m in zip(a,b))
            route.append(tuple(max(l,m) for l,m in zip(a,b)))
            cnt['merge'] += 1
        elif w[k] in SPLIT:
            for p in SPLIT[w[k]]:
                route.append(tuple(t if p&m else -1 for t,m in zip(src[k],MASK)))
            cnt['split'] += 1
        else:
            route.append(src[k])
    assert len(route)==len(outgoing)
    return outgoing,route


def Q_route(x, src, inv):
    t = r.transport(x, 2, inv)
    if inv:
        return t, [(a[0],b[1]) for a,b in zip(src, src[1:]+src[:1])]
    return t, [(b[0],a[1]) for a,b in zip(src, src[1:]+src[:1])]


def initial(w):
    ports=[]; labels=[]
    for s in w:
        row=[]
        for j in (0,1):
            row.append(len(ports) if s&MASK[j] else -1)
            if row[-1]>=0:ports.append(j)
        labels.append(tuple(row))
    return r.named(w),labels,tuple(ports)
def observe(z,l,p):
    a=[0]*len(p)
    for (_,s),row in zip(z,l,strict=True):
        for j,k in enumerate(row):
            if k!=-1:
                assert p[k]==j and a[k]==0
                a[k]=T[j][s]
            else:assert not s&MASK[j]
    assert all(a)
    return tuple(a)
def evolve(z,l,p,sign,counts):
    if sign==1:
        u,route=I_route(z,l,counts)
        pre,edge=Q_route(u,route,False)
        y=r.layer(pre);dst=edge
        inv,lab=Q_route(r.layer(y,True,True),dst,True)
        restored,src=I_route(inv,lab,Counter())
    else:
        pre=r.layer(z,True,True)
        edge=l
        u,route=Q_route(pre,l,True)
        y,dst=I_route(u,route,counts)
        tmp,lab=I_route(y,dst,Counter())
        inv,src=Q_route(tmp,lab,False)
        restored=r.layer(inv)
    k=restored.index(z[0])
    assert z==restored[k:]+restored[:k] and l==src[k:]+src[:k]
    both=[(a,b,s) for (a,b),(_,s) in zip(edge,pre,strict=True) if a>=0 and b>=0]
    e=[0]*len(p)
    for a,b,s in both:
        assert p[a]==0 and p[b]==1 and s&5 and s&10
        e[a]=e[b]=1
    return y,dst,tuple(e),both
def num(w):
    return ''.join(map(str,w))
def gen3():
    for n in range(2,6):
        for slots in combinations(range(2*n),3):
            for cc in product((1,2,3),repeat=3):
                w=[0]*n
                for i,c in zip(slots,cc):w[i//2]|=AB[i%2][c]
                yield tuple(w)
def family(name):
    if name=='all':return (w for n in range(1,5)for w in product(range(16),repeat=n)),1
    if name=='three':return gen3(),19
    if name=='B':return (tuple(int(c,16)for c in row['Z'])for row in csv.DictReader(open('memory/single_starts.csv'))),7
    if name=='witness':return [(4,6)],19
    raise ValueError(name)
def incidence(edges):
    # All permutations of carriers AND distinct meeting classes.
    if len(edges)!=2:return set()
    return {m for order in permutations(edges) for m in permutations((1,2,3))
            if all(m[i]==sum((i in pair)<<k for k,pair in enumerate(order))for i in range(3))}
def main(name):
    words,radius=family(name)
    sample=Counter();summary=Counter();logs=[]
    for w in words:
        z0,l0,p=initial(w)
        c0=observe(z0,l0,p)
        pairs=list(combinations(range(len(p)),2))
        summary['starts']+=1
        edges=set();cells=set();cross=0;who3=set();whochg=set()
        is3=len(p)==3
        for d in (1,-1):
            z,l,c=z0,l0,c0
            for tt in range(radius):
                y,dst,e,both=evolve(z,l,p,d,summary)
                v=observe(y,dst,p)
                summary['forward' if d==1 else 'backward']+=1
                summary['max_N']=max(summary['max_N'],len(y),len(z))
                flips=[];flips_ab=[]
                if is3:
                    for a,b,s in both:edges.add((a,b));cells.add(s)
                    who3.update(i for i in range(3)if v[i]==3 or c[i]==3)
                for i,j in pairs:
                    a,b,u,vv=c[i],c[j],v[i],v[j]
                    sample[d,e[i],e[j],a,b,u,vv]+=1
                    if (a==b)!=(u==vv):
                        if name=='witness':flips.append(str(i)+str(j))
                        if p[i]!=p[j]:
                            if name=='witness':flips_ab.append(str(i)+str(j))
                            if is3:
                                cross+=1
                                k=i if e[i] else j
                                whochg.add(k)
                                helper=3-i-j
                                assert e[helper] and e[i]!=e[j]
                                summary['cross_switches']+=1
                                if 3 not in (c[helper],v[helper]):
                                    summary['helper_without_3_during_cross_switch']+=1
                if name=='witness':
                    logs.append([tt*d,(tt+1)*d,r.hx(z),r.hx(y),len(z),len(y),num(c),num(v),num(e),
                          ' '.join(f'{a}{b}' for a,b,s in both),' '.join(f'{s:X}'for a,b,s in both),
                          ' '.join(flips),' '.join(flips_ab)])
                z,l,c=y,dst,v
        if is3:
            summary['three']+=1
            if len(set(p))==2:summary['two_ports']+=1
            if len(edges)==2:
                mm=incidence(edges)
                assert len(mm)==2
                summary['both_edges']+=1
                k=next(i for i in range(3) if all(i in pair for pair in edges))
                assert all(m[k]==3 for m in mm)
                assert whochg<={k}
                if cross:summary['has_cross_switch']+=1
                if len(cells)>=8:
                    summary['at_least_8_inputs']+=1
                    assert cross>0
                if len(who3)==3:summary['all_three_visit_3']+=1
            else:assert len(cells)<8
            if name=='witness':
                summary['assignments']=sorted(mm)
                summary['edges']=sorted(edges)
                summary['joint_table_preimages']=''.join('%X'%s for s in sorted(cells))
                summary['central_index']=k
                summary['ports']=num(p)
    if logs:
        with open('46.csv','w',newline='') as f:
            wr=csv.writer(f);wr.writerow('t end before after N N_end colors colors_end contacts edge_AB pre_L_mask flips cross_flips'.split());wr.writerows(logs)
    summary['unordered_pair_steps']=sum(sample.values())
    for d in (1,-1):
        cases={(x,y,a,b,u,v)for dd,x,y,a,b,u,v in sample if dd==d}
        for x,y,a,b,u,v in cases:
            mask=2 if d==1 else 1
            assert ((a==b)!=(u==v))==bool((x!=y) and a&mask and b&mask)
        summary['switched_'+str(d)]=sum(count for (dd,x,y,a,b,u,v),count in sample.items() if dd==d and (a==b)!=(u==v))
    data={'stats':summary,'transitions':[list(k)+[cnt]for k,cnt in sorted(sample.items())]}
    Path(name+'.json').write_text(json.dumps(data,indent=1)+'\n')
    print(name,dict(summary))
if __name__=='__main__':main(sys.argv[1])
