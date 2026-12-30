"""Конечная сверка прямым применением 16 масок. Индукция отдельно в blind.py."""
from blind import U, V
from collections import Counter
from pathlib import Path
import csv

F=tuple(map(lambda u:int(u,16),'048C15D92EA6FB73'))
L={1:F,-1:tuple(F.index(i) for i in range(16))}

def parse(w):
    a=b=0; z=[]
    for u in w:
        m=int(u,16)
        z.append((m,a if m&5 else None,b if m&10 else None))
        a+=bool(m&5); b+=bool(m&10)
    return z

def translate(z,s):
    return [((x&10)|(y&5),j,b) for i,(x,a,b) in enumerate(z)
            for y,j,k in [z[(i+s)%len(z)]]]

def paint(z,s): return [(L[s][m],a,b) for m,a,b in z]

def evolve(z,s):
    y=z if s==1 else translate(paint(z,-1),-1)
    v=[];T=[];E=[];actions=[]
    for i,(m,a,b) in enumerate(y):
        n,j,k=y[(i+1)%len(y)]
        if a is not None and b is not None:
            T.append((a,b))
            if m!=(12 if s==1 else 3): E.append((a,b))
        if m==3:
            v.extend([(1,a,None),(2,None,b)]);actions.append((1,a,b))
        elif m==12:
            v.extend([(8,None,b),(4,a,None)]);actions.append((1,a,b))
        elif (m,n)==(1,2):
            v.append((3,a,k));actions.append((-1,a,k))
            if s<0:E.append((a,k))
        elif (m,n)==(8,4):
            v.append((12,j,b));actions.append((-1,j,b))
            if s>0:E.append((j,b))
        elif (y[i-1][0],m) not in ((1,2),(8,4)): v.append((m,a,b))
    if s==1:v=paint(translate(v,1),1)
    return v,y,(sorted(T),sorted(E),sorted(actions))

def profile(z):
    a,b=zip(*[(m&5,m&10) for m,i,j in z])
    return [Counter(zip(b,a[d:]+a[:d])) for d in range(len(z))]

def verify_cover(x,y,s,h):
    m=len(x)//6
    assert y not in x+x and sorted(x)==sorted(y)
    assert all(w not in (w+w)[1:-1] for w in (x,y))
    z,w=parse(x),parse(y)
    for t in range(h):
        assert [p[1:] for p in z]==[p[1:] for p in w]
        assert profile(z)==profile(w)
        z,j,g=evolve(z,s); w,l,f=evolve(w,s)
        assert g==f and [p[1:] for p in j]==[p[1:] for p in l]
    print('m=%d, s=%+d, checked %d full steps'%(m,s,h))

def verify_base(s,rows):
    v=[parse(U),parse(V)]
    total=0
    for k in [-1,0,1,2,3,4]:
        def val(text):
            if 'k' not in text:return int(text)
            a,b=text[:-1].split('+')
            return int(a)+k*int(b)
        local=0
        for r in rows:
            if int(r['sign'])!=s or (k<0)!=(r['phase']=='prefix'):continue
            assert local==val(r['t'])
            for u in range(val(r['dt'])):
                for l,name in enumerate(('cU','cV')):
                    v[l],z,(T,E,g)=evolve(v[l],s)
                    b,=[j for j,p in enumerate(z) if p[2]!=None]
                    x=sorted((i,(s*(j-b))%len(z),(m&1)+((m&4)//2))
                             for j,(m,i,_) in enumerate(z) if i is not None)
                    if u==0:
                        assert val(r['L'])==len(z)
                        assert [val(r['x'+str(i)]) for i in range(5)]==[a for i,a,c in x]
                        assert r[name]==''.join(str(c) for i,a,c in x)+str((z[b][0]&2)//2+(z[b][0]&8)//4)
                    for e,p in ((T,'T'),(E,'E')):
                        assert e==([(int(r[p]),0)] if u==0 and r[p] else [])
                    assert g==([(-1 if r['action'].startswith('merge') else 1,int(r['tag']),0)]
                               if u==0 and r['action'] else [])
                local+=1; total+=1
    print('m=1, s=%+d, checked %d full steps'%(s,total))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Запускать без -O')
    with Path(__file__).with_name('blind.csv').open() as f: data=list(csv.DictReader(f))
    for sign in [1,-1]:
        verify_base(sign,data)
        verify_cover(U+U+V+V+V,U+V+U+V+V,sign,128)
        A,B='4E5501','4B5501'
        x=A+A+A+B+B+B; y=A+A+B+A+B+B
        for old,new in [(U+U+U+V+V+V,x),(U+U+V+U+V+V,y)]:
            tagged=evolve(parse(old),1)[0]
            assert [(m,(i-1)%30 if i is not None else None,k) for m,i,k in tagged]==parse(new)
        assert tuple(sum(bool(m&(1<<j)) for m,i,k in parse(x)) for j in range(4))==(21,6,21,6)
        verify_cover(x,y,sign,128)
