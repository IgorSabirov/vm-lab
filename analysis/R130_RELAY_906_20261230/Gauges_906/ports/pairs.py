"""One-bit observation of a tagged crossing. No input files required."""
import sys, csv
from pathlib import Path
from collections import Counter
from itertools import product, combinations_with_replacement, combinations
from check import dense, balanced, col, event, bitstreams

def read(z,s):
    codes=[0]*6
    E=[]
    def put(i,j,k):
        assert codes[i]==codes[j+3]==0
        E.append((i,j))
        codes[i]=codes[j+3]=k
    for u,(m,i,j) in enumerate(z):
        w,a,b=z[(u+1)%len(z)]
        if i is not None and j is not None and m!=(12 if s>0 else 3):
            r,c=col(m)
            put(i,j,3*(r-1)+c)
        if (m,w)==(8,4) and s>0:put(a,j,5)
        if (m,w)==(1,2) and s<0:put(i,b,1)
    assert tuple(codes[:3])==event(z,s)
    return tuple(codes),sorted(E)
def run(w,s,h):
    x=dense.parse(w)
    rows=[]
    for t in range(h):
        a,x=dense.step(x,s)
        rows.append(read(a,s)[0])
    return rows
def check3(w):
    z=x=dense.parse(w)
    arr=[]
    for t in range(3):
        a,x=dense.step(x,1)
        arr.append((a,read(a,1)))
    if not any(x[i:]+x[:i]==z for i in range(len(x))):return 0
    stable=True
    for t,(a,(bits,E)) in enumerate(arr):
        assert E==[(i,(i-t)%3)for i in range(3)]
        b,z=dense.step(z,-1)
        assert read(b,-1)==arr[2-t][1]
        if len(a)!=3:stable=False
        if len(a)==3:assert sorted((i,j)for _,i,j in a)==E
    assert stable==('3'not in w)
    return 2 if stable else 1

def write(name,header,rows):
    with (dest/(name+'.csv')).open('w') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(header.split())
        writer.writerows(rows)
def separate(q,v):
    return [sum(c for i,c in enumerate(x) if q>>i&1) for x in v]
def collisions(words,label):
    bins={}
    for i,w in enumerate(words):
        a,b,c=[n[label]-1 for n in obs[w][0][:3]]
        bins.setdefault((a,b,c),[]).append(i)
    m=[]
    for q in range(512):
        groups=[0]*8
        for (a,b,c),ids in bins.items():
            v=(q>>a&1)+2*(q>>b&1)+4*(q>>c&1)
            groups[v]+=sum(1<<i for i in ids)
        mask=0
        for g in groups:
            h=g
            while h:
                x=h&-h
                h-=x
                mask|=h<<((x.bit_length()-1)*63)
        m.append(mask)
    return m
if __name__=='__main__':
    dest=Path(sys.argv[1] if len(sys.argv)>1 else 'data')
    dest.mkdir(exist_ok=True)
    words=[''.join(w)for w in product('3679BCDEF',repeat=3)]
    obs={w:[run(w,s,12)for s in (1,-1)]for w in words}
    kinds={w:check3(w)for w in words}
    p=[w for w in words if kinds[w]]
    c=[w for w in words if kinds[w]==2]
    assert (len(p),len(c))==(84,63)
    write('period3','word constant_length colours_A_first_three',[(w,int(w in c),' '.join(''.join(map(str,r[:3]))for r in obs[w][0][:3]))for w in p])
    sites='A0 A1 A2 B0 B1 B2'.split()
    matrix=[]
    for i,name in enumerate(sites):
        freq=Counter(obs[w][0][0][i]for w in c)
        counts=[freq[j]for j in range(1,10)]
        assert counts==[0,12,9,12,0,9,9,9,3]
        matrix.append([name]+counts)
    write('marginals63','site c11 c12 c13 c21 c22 c23 c31 c32 c33',matrix)
    D=[collisions(c,i) for i in range(6)]
    rows=[]
    for i,j in combinations_with_replacement(range(6),2):
        # Equal masks are interchangeable, their multiplicities sum to 512 per site.
        X,Y=Counter(D[i]),Counter(D[j])
        n=0;best=1954;good=0
        for a,na in X.items():
            for b,nb in Y.items():
                count=(a&b).bit_count()
                n+=na*nb
                good+=na*nb*(count==0)
                if count<best:best=count
        assert n==512**2 and good==0
        rows.append([sites[i],sites[j],n,good,best])
    write('two_sites','first second functions separating min_colliding_pairs',rows)
    print('min collisions',sorted(set(r[-1]for r in rows)))
    rows=[];depth=[]
    for side in [0,3]:
        short=[bitstreams([r[side:side+3]for r in obs[w][0][:3]])for w in p]
        arr=[bitstreams([r[side:side+3]for u in obs[w]for r in u])for w in words]
        win=[]
        for q in range(512):
            ids=separate(q,short)
            n=len(set(ids))
            witness=next((f'{p[k]} {p[ids.index(value)]}' for k,value in enumerate(ids) if ids.index(value)<k),'')
            rows.append(['AB'[side//3],q,n,witness])
            if n!=84:continue
            win.append(q)
            long=separate(q,arr)
            for b in (True,False):
                values=[v for w,v in zip(words,long) if not b or balanced(w)]
                def first(sign):
                    for h in range(1,13):
                        mask=(1<<(3*h))-1
                        mask=(mask if sign>=0 else 0)+(mask<<36 if sign<=0 else 0)
                        if len(set(v&mask for v in values))==len(values):return h
                    raise AssertionError
                depth.append(['AB'[side//3],q,len(values),first(1),first(-1),first(0)])
        assert win==[121,151,360,390]
    write('classify','side q period3_distinct periodic_witness',rows)
    write('four','side q pool plus minus both',depth)
    print(*depth,sep='\n')
