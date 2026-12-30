"""Pointwise causal tests, preserving G and all occupied port positions."""
from pathlib import Path
from itertools import product
from collections import Counter
import csv,sys
BASE=Path(__file__).resolve().parent
sys.dont_write_bytecode=True
sys.path.insert(0,str(BASE.parent/'source'))
import dense as D
D.law='G'
if not __debug__:raise ValueError('do not use -O')
def mask(a,b):return (a&1)+((a&2)<<1)+2*(b&1)+4*(b&2)
def pair(m):return (m&1)|((m>>1)&2),(m>>1&1)|(m>>2&2)
def text(z):return ''.join('%X'%m for m,_,_ in z)
def window(s,x):
    a,b,u,v,r,p=x
    cols=[(u,b),(0,r),(p,0),(a,v)]if s>0 else [(a,u),(r,p),(v,b)]
    return ''.join('%X'%mask(*ab) for ab in cols)
def H(x):
    a,b,u,v,r,p=x
    return int(a==b and u==v and r==p and len({a,u,r})==2)
def S(s,x):
    a,b,u,v,r,p=x
    return int(a==b and (a!=2 if s<0 else r==p==2 and (a==3 or a==2 and u!=2 and v!=2)))
def prepare(w,s):
    z=D.step(D.parse('09'+w[0]+'609'+w[1]+'6'),s)[1]
    size=4 if s==1 else 3
    found=0
    for i in range(len(z)):
        z1=z[i:]+z[:i]
        cols=[pair(m)for m,_,_ in z1[:size]]
        if s==1:
            (u,b),(j,r),(p,k),(a,v)=cols
            if j or k:continue
        else:
            (a,u),(r,p),(v,b)=cols
            if p!=1 or r!=1:continue
        x=(a,b,u,v,r,p)
        assert text(z1[:size])==window(s,x)
        found+=1
        yield i,x,z1
    assert found==2
def paint(z,s,x):
    w=window(s,x)
    return [(int(c,16),j,k) for c,(_,j,k) in zip(w,z)]+z[len(w):]
def evaluate(z,s):
    i,j=(3,0)if s==1 else(0,2)
    edge=z[i][1],z[j][2]
    path=[]
    for _ in range(3 if s>0 else 2):
        pre,z=D.step(z,s)
        path.append(text(pre))
    m=next((m for m,a,b in pre if (a,b)==edge),0)
    return int(m in (3,12)),('%X'%m if m else '-'),' '.join(path)
def store(name,rows):
    with (BASE/name).open('w')as out:
        wr=csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator='\n')
        wr.writeheader();wr.writerows(rows)
def trial():
    configs=list(product((1,2,3),repeat=6))
    windows=[];witnesses=[];counts=[];dependence=[]
    for s in (1,-1):
        tab={}
        for x in configs:
            code=window(s,x)
            split,m,path=evaluate(D.parse(code),s)
            assert split==S(s,x)
            tab[x]=split
            windows.append(dict(sign=s,abuvrp=''.join(map(str,x)),window=code,H=H(x),split=split,
                                pre_target=m,pre_I=path))
        for j,column in enumerate('abuvrp'):
            n=0
            for x in configs:
                for value in range(x[j]+1,4):
                    y=x[:j]+(value,)+x[j+1:]
                    n+=tab[x]!=tab[y]
            dependence.append(dict(sign=s,colour=column,edges=729,changes=n))
        opt={};edges=Counter()
        for w in map(''.join,product('679BDEF',repeat=2)):
            for pos,x,z in prepare(w,s):
                assert H(x)==S(s,x)==evaluate(z,s)[0]
                for y in configs:
                    if x==y:continue
                    bits=sum((a^b).bit_count()for a,b in zip(x,y))
                    key=(H(x),H(y),S(s,y))
                    edges[key,bits]+=1
                    if bits>0:
                        znew=paint(z,s,y)
                        split,m,path=evaluate(znew,s)
                        assert split==S(s,y)
                        if key not in opt or bits<opt[key]['bits']:
                            opt[key]=dict(sign=s,H0=key[0],S0=key[0],H1=key[1],S1=key[2],bits=bits,centers=w,cut=pos,
                                          before=window(s,x),after=window(s,y),
                                          ring0=text(z),ring1=text(znew),target0=evaluate(z,s)[1],target1=m,pre_I=path)
        print(s,'counts',Counter((H(x),S(s,x))for x in configs),'edges',sum(edges.values()))
        assert sum(edges.values())==98*728
        assert opt[1,0,1]['bits']==1 and opt[1,1,0]['bits']==(2 if s==1 else 4)
        witnesses.extend(opt[k]for k in sorted(opt))
        counts.extend(dict(sign=s,H0=k[0],H1=k[1],S1=k[2],bits=b,count=m)for(k,b),m in sorted(edges.items()))
    store('windows.csv',windows);store('witnesses.csv',witnesses)
    store('edges.csv',counts);store('dependence.csv',dependence)
if __name__=='__main__':trial()
