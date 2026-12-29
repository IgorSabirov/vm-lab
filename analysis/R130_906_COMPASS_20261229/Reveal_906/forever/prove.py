"""Exact named 906 example and modular certificate. Run with a fresh output directory."""
import sys,csv
from collections import Counter
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
sys.path.insert(0,str(Path(__file__).resolve().parent/'engine'))
import internal as ref
r=ref.r
if not __debug__:raise RuntimeError('Assertions required')
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
assert not list(out.iterdir())
S=(6,7,9,11,13,14,15)
laws=('joint','plus','minus')
def write(file,cols,rows):
    with (out/file).open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(cols.split());w.writerows(rows)
def U(v,l,d):return ref.step(v,l,True,d<0,False,1)
def weight(v):return sum(r.abs2(x) for x in v.values())
def neg(x):return (-x[0],-x[1])
def dist(v,key):
    c=Counter()
    n=weight(v)
    for z,b in v.items():c[key(z)]+=F(r.abs2(b),n)
    return c
def TV(p,q):return sum(abs(p[z]-q[z])for z in p.keys()|q.keys())/2
def action(z):
    vals=[]
    for i,(u,m)in enumerate(z):
        v,n=z[(i+1)%len(z)]
        if m in (3,12):vals.append((m,u,1))
        if (m,n)in ((1,2),(8,4)):vals.append((m+n,r.glue(u,v),-1))
    return tuple(sorted(vals))
def block(law):
    # 4 times local unitary on S. Reference gives order of input and output explicitly.
    cols={i:dict(ref.site(i,law,False))for i in S}
    for i in S:
        direct=U({r.initial('%X'%i):r.ONE},law,1)
        assert all(len(z)==1 for z in direct)
        assert {z[0][1]:a for z,a in direct.items()}==cols[i]
    return [[cols[i].get(j,r.ZERO) for i in S]for j in S]
def mv(M,v,mod=None):
    res=[]
    for row in M:
        acc=r.ZERO
        for a,b in zip(row,v):acc=r.add(acc,r.mul(a,b))
        res.append(tuple(x%mod for x in acc)if mod else acc)
    return tuple(res)
def short(v):return ' '.join('%d,%d'%x for x in v)
def sub(v):
    t=Counter()
    for z,a in v.items():
        if len(z)==1 and z[0][1] in S:
            k=z[0][1]
            assert k not in t
            t[k]=a
    return tuple(t.get(k,r.ZERO) for k in S)
modular=[];tr=[];raw=[];matrix=[];unary=[];tails=[]
def test(l):
    M=block(l)
    for j,row in zip(S,M):
        for k,(a,b)in zip(S,row):matrix.append([l,'%X'%j,'%X'%k,a,b])
    z=r.initial('3')
    pre=U({z:r.ONE},l,-1)
    x=next(k for k in pre if len(k)==2)
    y=next(k for k in pre if ref.word(k)=='F')
    assert ref.word(x) in ('84','48')
    ph=(0,1) if l=='joint' else r.ONE
    pair=[{x:r.ONE,y:q}for q in (ph,neg(ph))]
    # Check the first outgoing columns including names, both orders of the local phase.
    fst=[U(v,l,1)for v in pair]
    if l=='joint':
        assert fst==[{r.initial('3'):(4,4)},{r.initial('F'):(4,-4)}]
    else:
        assert fst==[{r.initial('7'):(4,0),r.initial('B'):(4,0)},
                     {r.initial('3'):(0,4),r.initial('F'):(0,-4)}]
    for d in (1,-1):
        P=pair;V=None
        for h in range(0,21):
            if h:
                prior=P
                P=[U(v,l,d)for v in P]
                for u,v in zip(prior,P):
                    assert U(v,l,-d)=={z:(16*a,16*b)for z,(a,b)in u.items()}
                if d==1:
                    if V is not None:assert tuple(mv(M,v)for v in V)==tuple(map(sub,P))
                    V=tuple(map(sub,P))
                Q=prior if d==1 else P
                tvI=TV(*[dist(v,lambda z:action(z if d==1 else r.geom(z)))for v in Q])
                if d==-1:assert not tvI
                if d==1 and h==2:assert tvI==(1 if l=='joint'else F(1,2))
            else:tvI=''
            assert all(weight(v)==2*16**h for v in P)
            tv=TV(*[dist(v,lambda z:z)for v in P])
            assert (tv>0)==(h>0 and d==1)
            if h==1 and d==1:assert tv==1
            if l=='joint'and d==1 and h:
                assert [dist(v,ref.word)['F']for v in P]==[0,F(1,2**(h-1))]
                if h==9:assert tv==F(63,64)
            tr.append([l,d,h*d,*map(len,P),tv,tvI])
            if h<3:
                for tag,v in zip('+-',P):
                    for a,b in sorted(v.items()):raw.append([l,d,d*h,tag,ref.word(a),repr(a),*b,4**h])
    # Unbounded conclusion uses the induction in PROOF.md. This table only spot-checks it.
    T={x:r.ONE}
    for j in range(421):
        z=next(iter(T))
        tails.append([l,j,len(z),ref.word(z)])
        T=U(T,l,-1)
        assert len(T)==1 and len(next(iter(T)))>=2
    # Search all unordered pairs of one-vertex words with both ports occupied.
    for d in (1,-1):
        q={w:{r.initial(w):r.ONE}for w in '3679BCDEF'}
        rows={p:[]for p in combinations(q,2)}
        for h in range(3):
            q={w:U(v,l,d)for w,v in q.items()}
            for a,b in rows:rows[a,b].append(TV(dist(q[a],lambda z:z),dist(q[b],lambda z:z)))
        for (a,b),v in rows.items():
            unary.append([l,d,a,b,*v])
            if not any(v):assert l=='joint' and d==-1 and a+b=='3F'
    if l=='joint':return
    # Remove initial normalisation and complex global factors. Both are immaterial.
    v,w=tuple(tuple((int(i in K),0)for i in S)for K in ((7,11),(15,)))
    init=v,w
    for j in range(1,1201):
        delta=tuple((r.abs2(u)-r.abs2(t))%7 for u,t in zip(v,w))
        assert any(delta)
        modular.append([l,j,short(v),short(w),' '.join(map(str,delta))])
        v,w=mv(M,v,7),mv(M,w,7)
        if (v,w)==init:break
    assert (v,w)==init and j==(480 if l=='plus' else 1200)
    print(l,'Gaussian vectors mod 7 return after',j,'steps')
for l in laws:test(l)
write('trace.csv','law direction t states_p states_m TV_basis TV_I',tr)
write('states.csv','law direction t vector mask named real imag denominator_without_sqrt2',raw)
write('matrix.csv','law output input real imag',matrix)
write('mod7.csv','law t v w differences',modular)
write('unary.csv','law direction x y TV1 TV2 TV3',unary)
write('tail.csv','law reverse_steps N mask',tails)
print('All checks passed')
