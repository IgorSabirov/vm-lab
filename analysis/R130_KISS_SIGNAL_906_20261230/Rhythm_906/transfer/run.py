#!/usr/bin/env python3
"""All tests are local. Numbers are integers. No third-party dependencies."""
import csv,gzip,sys,tempfile,subprocess,math,io
from pathlib import Path
from collections import Counter
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'source'))
import dense as D
import Hybrid_906 as H
D.law='G'
def compile_run(name,dest):
    with tempfile.TemporaryDirectory() as tmp:
        binary=Path(tmp)/'bin'
        subprocess.run(['g++','-O3','-std=c++17',str(HERE/(name+'.cpp')),'-o',str(binary)],check=True)
        with open(dest,'wb') as f:subprocess.run([str(binary)],stdout=f,check=True)
def cy(col,t):return ''.join(str(1+(int(c)-1+t)%3) for c in col)
def verify(z,s):
    seed=''.join('09'+x+'6' for x in z)
    u=D.parse(seed); y=H.named(tuple(int(m,16)for m in seed));d=len(z)
    first=0; view=[]
    for t in range(47):
        if not first and len(u)!=d*(3 if t*s%3==2 else 4):first=s*t
        if t in (0,23,46):
            a={i:(m&1)+2*bool(m&4) for m,i,j in u if i is not None}
            b={j:((m>>1)&1)+2*bool(m&8) for m,i,j in u if j is not None}
            view.append(''.join(str(c[k]) for c in (a,b) for k in range(1,3*d,3)))
            if t:view.append(str(len(u)))
            assert H.cyclic(H.word(y))==H.cyclic(tuple(m for m,i,j in u))
        if t<46:
            u=D.step(u,s)[1];y=(H.step if s==1 else H.undo)(y)
    return [z,str(s)]+view+[str(first)]
def boundary():
    with open(HERE/'boundary.csv','w',newline='')as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['d','z','sign','t','actual_length','scheduled_length','first_exit','initial','predicted','observed','ok'])
        for w in ('B7'+'F'*14,'B'+'F'*15+'7'+'F'*15):
            for s in (-1,1):
                d=len(w)
                u=D.parse(''.join('09'+x+'6' for x in w))
                y=H.named(tuple(m for m,i,j in u))
                first=0
                for j in range(50):
                    t=j*s
                    pred=d*(3 if t%3==2 else 4)
                    if not first and len(u)!=pred:first=t
                    assert H.cyclic(H.word(y))==H.cyclic(tuple(m for m,i,k in u))
                    a={i:(m&1)+2*bool(m&4) for m,i,k in u if i is not None}
                    b={k:((m>>1)&1)+2*bool(m&8) for m,i,k in u if k is not None}
                    v=''.join(str(c[k])for c in (a,b)for k in range(1,3*d,3))
                    if j==0:base=v
                    if j in (23,46) and (d==32 or s>0):assert cy(base,t)==v
                    out.writerow([d,w,s,t,len(u),pred,first,base,cy(base,t),v,int(cy(base,t)==v)])
                    u=D.step(u,s)[1];y=(H.step if s==1 else H.undo)(y)
                assert first=={(16,-1):-3,(16,1):46,(32,-1):-48,(32,1):49}[d,s]
def produce():
    if not __debug__:raise ValueError('Run without -O')
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)/'complete.csv'
        compile_run('report',path)
        with open(path)as fp:rows=list(csv.DictReader(fp))
    boundary()
    tab=Counter(); witnesses={}; check=0
    for row in rows:
        z=row['z'];s=int(row['sign']);d=len(z)
        a,b,c=row['initial'],row['at23'],row['at46']
        j=next((k for k in range(1,d)if any(a[(i+s*k)%d]==a[i+d]!='3' for i in range(d))),0)
        e=int(row['exit'])
        assert e==(s*3*j+(s==1) if j else 0)
        code=''.join(str(int(v)) for v in (b==cy(a,23*s),c==cy(a,46*s),c==cy(b,23*s)))
        group=(d,s,int(bool(e)),code)
        if d<=3 or group not in witnesses:
            assert verify(z,s)==list(row.values())
            check+=1
        row['j']=j;row['code']=code
        tab[group]+=1;witnesses.setdefault(group,row)
    assert len(set((r['z'],r['sign']) for r in rows))==len(rows)==39200
    with open(HERE/'all.csv.gz','wb')as raw:
        with gzip.GzipFile(fileobj=raw,mode='wb',filename='',mtime=0)as g:
            with io.TextIOWrapper(g,encoding='utf8',newline='')as f:
                w=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
                w.writeheader();w.writerows(rows)
    with open(HERE/'summary.csv','w',newline='')as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['d','direction','left','test','count']+list(rows[0]))
        for k,v in sorted(tab.items()):w.writerow(list(k)+[v]+list(witnesses[k].values()))
    print('All',len(rows),'directed traces. Cross-checked',check,flush=True)
    compile_run('extended',HERE/'extended.csv')
    with open(HERE/'extended.csv')as f:r=list(csv.DictReader(f))
    for u in r:
        n,s,e=map(int,[u['d'],u['sign'],u['exit']])
        stable=2*4**n+2*3**n-4*2**n+1
        assert int(u['words'])==(7**n-stable if e else stable)
        assert int(u['both_hits'])==(0 if e else stable)
        if n<=5:
            assert int(u['first_hit'])==sum(v for k,v in tab.items()if k[:3]==(n,s,e) and k[3][0]=='1')
        total=sum(int(x['classes']) for x in r if x['d']==str(n) and x['sign']==str(s))
        assert total==sum(7**math.gcd(n,k) for k in range(n))//n
    print('Extended',sum(7**n for n in range(2,9)),'starts for each direction')
if __name__=='__main__':produce()
