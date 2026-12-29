"""Exact witness. Run with Python 3 assertions enabled."""
import sys,csv
from pathlib import Path
from fractions import Fraction as F
root=Path(__file__).resolve().parent
sys.path[:0]=[str(root.parent/'review'),str(root.parent/'review'/'auditdiv')]
from discover import discover
from proof import trace
from induct import start,tick,prove,setlaw
import dense
assert __debug__
words=('109414','109444')
cert=[];cal=[];forward=[];history={};powers={}
for w in words:
    for s in (1,-1):
        R=discover(w,s,'G',2048)
        cert.append((w,s,*R))
        i,attempt,idx,a,n,g,b,d,h,kind,k=R
        assert kind=='root' and F(k)==F(g,h)==F(g*g,d)
        powers[w,s]=F(k)
        p,z=start(w,s);assert p==5 and len(z[1])==6
        if s==1:
            assert (a,g,b,d,h)==(28,2,20,4,2)
            pre,block,G,B,D=trace(w,s,a,n,None)
            assert (G,B,D)==(g,b,d)
            forward.append((pre,block))
            for name,data in [('prefix',pre),('block',block)]:
                for (u,v),two in sorted(data.items()):
                    for key,log in zip('TE',two):
                        for t,r,m in log:cal.append((w,name,u,v,key,t,r,m))
            c=[0]*4
            for j in range(idx):
                dt,z,y=tick(z,p,s);c=[i+j for i,j in zip(c,y)]
            assert c==[2,1,0,0]
            ref=z
            for j in range(n):dt,z,y=tick(z,p,s)
            assert prove(ref,z,n,p,s)['counts']==[1,1,0,0]
        z=dense.parse(w);history[w,s]=[]
        for t in range(256):
            history[w,s].append(z)
            y,z=dense.step(z,s)
assert [powers[w,s] for w in words for s in (1,-1)]==[1,F(1,3),1,F(28,5)]
for phase,(x,y) in enumerate(zip(*forward)):
    assert set(x)==set(y)=={(i,0)for i in range(5)}
    for pair in x:
        for a,b in zip(x[pair],y[pair]):
            assert [(t,k)for t,k,m in a]==[(t,k)for t,k,m in b]
            if pair!=(3,0):assert a==b
            else:
                assert [m for t,k,m in a]==['7','B']*(2-phase)
                assert [m for t,k,m in b]==['6','E']*(2-phase)
    assert sorted((t,k,m,i)for (i,j),v in x.items()for t,k,m in v[0]if m in ['3','C'])==(
        [(9,0,'3',4),(17,0,'C',0),(23,0,'3',4)] if phase==0 else [(7,2,'C',0),(13,2,'3',4)])
l,r=words
for a,b in zip(history[l,1],history[r,1]):
    assert len(a)==len(b)
    for (m,u,v),(M,U,V) in zip(a,b):
        assert (u,v)==(U,V)
        assert (m^M) in ((1,4,5) if u==3 else (0,))
t=next(i for i,(x,y) in enumerate(zip(history[l,-1],history[r,-1]))if len(x)!=len(y))
print('First backward difference',t,*[len(history[w,-1][t])for w in words])
for name,col,data in [('blocks','word sign search_steps attempts anchor_step anchor_t block_steps g b d h mode kappa',cert),('events','word phase A B channel offset slope mask',cal)]:
    with (root/(name+'.csv')).open()as f:
        assert list(csv.reader(f))==[col.split()]+[list(map(str,r))for r in data]
print('Identical forward T, E times, geometry and all but one pair of masks confirmed.')
