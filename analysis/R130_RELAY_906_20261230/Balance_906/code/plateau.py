"""Two independently stationary information readings. No initial equality filter."""
import csv,sys,math,itertools
from collections import Counter
from pathlib import Path
from aliases import dense,cut,marks,rot,weight
def H(*c):
    # For fixed M this integer determines H injectively.
    return math.prod(i**i for i in c)
def entropy_count(M,p,x):
    return H(M-x,M-p,p+x-M)
def triples(limit):
    # h(X) constant forces each X to be a or M-a, excluding 0 and M.
    rows=[]
    for M in range(2,limit+1):
        feasible=stable=0
        for a in range(1,M//2+1):
            for p,x,y in itertools.product(sorted({a,M-a}),repeat=3):
                if min(p+x,x+y)<M: continue
                feasible+=1
                if entropy_count(M,p,x)==entropy_count(M,x,y):
                    stable+=1
                    assert p==y
                    assert p==x or p+x==M
        rows.append([M,feasible,stable])
    return rows
def colours(z):
    return [{i:(m&1)+2*int(bool(m&4))for m,i,j in z if i!=None},
            {j:int(bool(m&2))+2*int(bool(m&8))for m,i,j in z if j!=None}]
def decode(rec,t,s):
    # rec contains chronological pre-I colours of a given label at actual E only.
    j,k=sorted((v for v in rec if (v-t)*s>=0),reverse=s==-1)[:2]
    x,y=rec[j]//2,rec[k]//2
    if not x:c=1
    elif s>0:c=2 if y else 3
    else:c=2 if y==int((j-k)%2==0)else 3
    assert c==rec[j]
    d=abs(t-j)
    if s==1 and d:
        c={1:3,2:1,3:2}[c]
        d-=1
    if d%2:c={1:2,2:1,3:3}[c]
    return c
def trial(w,expected):
    begin=dense.parse(w);z=begin
    t=0;states=[];M=[len(v)for v in colours(z)]
    while True:
        states.append(z)
        y,z=dense.step(z,1)
        t+=1
        if rot(cut(z))==rot(w):break
        assert t<500
    q=t
    assert len(set(map(len,states)))>1
    rec=[{i:{} for i in d}for d in colours(begin)]
    for s in (-1,1):
        z=begin
        for n in range(3*q+1):
            y,z=dense.step(z,s)
            j=n if s==1 else -n-1
            cs=colours(y)
            if s<0:
                assert cs==colours(z)
                assert marks(y,-1)==marks(z,1)
            for a,b,x,v in marks(y,s):
                for D,i in enumerate((a,b)):rec[D][i][j]=cs[D][i]
    rows=[];K=[set(),set()]
    for t,z in enumerate(states):
        cs=colours(z)
        out=[]
        for D,d in enumerate(cs):
            for i,c in d.items():
                for s in (-1,1):assert decode(rec[D][i],t,s)==c
            c=Counter(d.values()); x=c[2]+c[3]
            out.extend([c[1],c[2],c[3],H(x,M[D]-x),H(c[1],c[2],c[3])])
        for j in [0,1]:K[j].add((out[3+j],out[8+j]))
        rows.append([w,t,q,cut(z),weight(cut(z)),len(z),*out])
    assert [len(v)==1 and all(r<m**m for r,m in zip(next(iter(v)),M))for v in K]==expected
    return rows
def main(base):
    tab=triples(256)
    rows=[]
    for w,e in [('348',[False,True]),('69F',[True,False]),('3DE',[True,True]),('3DEAA',[True,True]),('00300D0E',[True,True])]:
        rows.extend(trial(w,e))
    for name,cols,data in [('plateau','word step period state load size a1 a2 a3 binA ternA b1 b2 b3 binB ternB',rows),
                           ('counts','M feasible_triples stationary_triples',tab)]:
        with open(base/(name+'.csv'),'w')as f:
            w=csv.writer(f,lineterminator='\n');w.writerow(cols.split());w.writerows(data)
    print('two plateau tests:',len(rows),'slices;',sum(v[1]for v in tab),'possible nonzero constant binary entropy triples')
if __name__=='__main__':main(Path(sys.argv[1]))
