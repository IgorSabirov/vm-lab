"""Prove each tail from scratch at a scheduled anchor, verify all pair clocks."""
import sys,csv,argparse
from fractions import Fraction as F
from pathlib import Path
if not __debug__:raise RuntimeError("Run without Python -O")
root=Path(__file__).resolve().parent
sys.path[:0]=[str(root.parent/'review'),str(root.parent/'review'/'auditdiv')]
from discover import discover
from proof import trace
from induct import start,tick,prove,setlaw
import dense
cli=argparse.ArgumentParser(description=__doc__)
cli.add_argument('--discover',action='store_true',help='also rediscover all anchors')
cli.add_argument('--output',type=Path,help='export checked results to a directory')
args=cli.parse_args()
def verify(name,columns,rows):
    table=[columns.split()]+[list(map(str,row))for row in rows]
    if args.output:
        args.output.mkdir(parents=True,exist_ok=True)
        with (args.output/(name+'.csv')).open('w')as f:
            csv.writer(f,lineterminator='\n').writerows(table)
    else:
        with (root/(name+'.csv')).open()as f:assert list(csv.reader(f))==table
L,R='1157B','1517B'
assert sorted(L)==sorted(R)
setlaw('G')
summary=[];anchors=[];events=[];clocks=[];dense_rows=[]
cert={};terms={};A={};powers={};hist={}
with (root/'schedule.csv').open()as f:schedule=list(csv.DictReader(f))
assert len(schedule)==4
for row in schedule:
    w=row['word'];s,i,n=map(int,[row['sign'],row['anchor_step'],row['block_steps']])
    if args.discover:
        D=discover(w,s,'G',131072)
        assert D[-2]=='root' and (D[2],D[4])==(i,n)
    p,z=start(w,s);assert p==5 and len(z[1])==7
    tt=0;counts=[0]*4
    for j in range(i):
        dt,z,y=tick(z,p,s);tt+=dt
        counts=[x+y for x,y in zip(counts,y)]
    ref=z
    for j in range(n):dt,z,y=tick(z,p,s)
    proof=prove(ref,z,n,p,s)
    g,b,d,h=map(proof.get,('delta_L','duration0','duration_slope','passages_per_pair'))
    assert d==h*g>0 and F(proof['kappa'])==F(g,h)
    powers[w,s]=F(g,h)
    summary.append((w,s,i,tt,ref[0],n,g,b,d,h,F(g,h),*counts,*proof['counts']))
    for m,(x,c,dx) in enumerate(zip(ref[1],ref[2],proof['delta_x'])):
        anchors.append((w,s,'A'+str(m)if m<5 else 'B'+str(m-5),x,c,dx))
    if s==1:
        assert (tt,g,b,d,h)==(40,2,14,2,1)
        assert counts==[4,4,0,0] and proof['counts']==[1,1,0,0]
        pre,block,G,B,D=trace(w,s,tt,n,None)
        assert (G,B,D)==(g,b,d)
        cert[w]=pre,block
        for phase,log in [('prefix',pre),('block',block)]:
            for (u,v),both in sorted(log.items()):
                for channel,ev in zip('TE',both):
                    for t,k,m in ev:events.append((w,phase,u,v,channel,t,k,m))
    z=dense.parse(w);hist[w,s]=[];J=0
    for t in range(256):
        hist[w,s].append(z)
        y,z=dense.step(z,s)
        e=0
        for m,(mask,u,v) in enumerate(y):
            if u is not None and v is not None and mask!=(12 if s==1 else 3):e+=1
            if (mask,y[(m+1)%len(y)][0])==((8,4)if s==1 else (1,2)):e+=1
        dense_rows.append((w,s,t,len(y),J,e));J+=e
assert [powers[w,s]for w in [L,R]for s in [1,-1]]==[2,F(100,111),2,20]
for w in [L,R]:
    A[w]=(powers[w,1]-powers[w,-1])/10
    print(w,'k+',powers[w,1],'k-',powers[w,-1],'A',A[w])
    pre,block=cert[w]
    assert set(pre)==set(block)=={(u,v)for u in range(5)for v in range(2)}
    for pair in sorted(pre):
        tp,ep=pre[pair];tb,eb=block[pair]
        # The unique E event in a block is at 40 + 14k + k(k-1) + c + r*k.
        # Expand as a polynomial of j=k+len(ep). Verify all earlier j too.
        assert len(eb)==1
        (c,r,m),=eb
        a=len(ep);b=13+r-2*a;q=40+c-a*(a+b)
        assert ep==[(j*j+b*j+q,0,m)for j in range(a)]
        if pair==(4,0):
            assert m=='F'
            for T,E in [(tp,ep),(tb,eb)]:
                assert T==[z for x,y,_ in E for z in [(x-1,y,'C'),(x,y,'F')]]
        else:assert tp==ep and tb==eb
        terms[w,pair]=(b,q,m)
    for ev in (pre,block):
        for pair,(T,E) in ev.items():
            for _,_,m in T:
                assert (m=='3')==(pair==(3,1))
                if m=='C':assert pair==(4,0)
    assert terms[w,(3,1)]==(5,4,'3') and terms[w,(4,0)]==(7,2,'F')
for logl,logr in zip(cert[L],cert[R]):
    for pair in logl:
        for l,r in zip(logl[pair],logr[pair]):
            assert [(t,b)for t,b,m in l]==[(t,b)for t,b,m in r]
diff=[]
for pair in sorted(cert[L][0]):
    b,q,m=terms[L,pair];B,Q,M=terms[R,pair]
    assert (b,q)==(B,Q)
    if m!=M:diff.append((q,*pair,m,M))
    clocks.append((*pair,b,q,m,M,int(pair==(4,0))))
assert sorted(diff)==[(2,1,1,'D','9'),(3,2,1,'B','E'),(4,1,0,'9','D'),(5,2,0,'F','E')]
for x,y in zip(hist[L,1],hist[R,1]):
    assert len(x)==len(y)
    for (m,u,v),(M,U,V) in zip(x,y):
        assert (u,v)==(U,V)
        assert (m^M)in ((1,4,5)if u in (1,2)else(0,))
assert [x[2:]for x in dense_rows if x[:2]==(L,1)]==[x[2:]for x in dense_rows if x[:2]==(R,1)]
t=next(i for i,(x,y)in enumerate(zip(hist[L,-1],hist[R,-1]))if len(x)!=len(y))
assert (t,len(hist[L,-1][t]),len(hist[R,-1][t]))==(2,6,7)
print('All ten clocks, split times and forward geometry coincide. First different backward lengths at 2.')
verify('blocks','word sign anchor_step anchor_t u_anchor block_steps g b d h kappa pre_Sout pre_Sin pre_Mout pre_Min block_Sout block_Sin block_Mout block_Min',summary)
verify('anchors','word sign tag x color dx',anchors)
verify('events','word phase A B channel offset slope mask',events)
verify('clocks','A B b c mask1157B mask1517B extra_T',clocks)
verify('dense','word sign t u J_before passes',dense_rows)
