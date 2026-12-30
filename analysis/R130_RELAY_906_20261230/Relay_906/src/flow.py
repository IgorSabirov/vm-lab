"""Tests at the input of the reverse I. q runs along the backward ray."""
from confirm import *
from itertools import product
def move(a):
    u,v,w=a
    return w+1,u+1,v
def plus(a,d):return tuple(x+d for x in a)
def local(a,b):
    u,v,w=a;h,i,j=b;m=sum(a)
    assert sum(b)==m
    assert all(d[0]%2==1 and d[1]%2==d[2]%2==0 and min(d)>0 for d in (a,b))
    delta=m-w-j
    return delta,delta-i,delta-v
def state(a,b):
    m=sum(a);d,p,r=local(a,b)
    return m,(0,m-a[2],a[0],0,m-b[0],b[2]),(1,3 if p>0 else 2,2 if r>0 else 3,1,2 if p>0 else 3,3 if r>0 else 2)
def formal(a,b):
    n,x,c=state(a,b)
    M,X,C=state(plus(a,2),plus(b,2))
    assert C==c and M==n+6
    return Aff(n,6),tuple(Aff(j,k-j) for j,k in zip(x,X)),c
def check(a,b):
    f=formal(a,b)
    t=Aff(0);Z=[];P=[];R=[];events=[];steps=0;expected=[]
    for n in range(3):
        d,p,r=local(a,b);Z.append(t);P.append(t+p);R.append(t+r)
        assert t.a>=0 and t.b==2*n
        for when,i,j,x,y in [(P[-1],(n+1)%3,(1-n)%3,3,1),(R[-1],(n-1)%3,(-1-n)%3,1,3)]:
            if when.a<0:when+=Aff(sum(a)+4,6)
            expected.append((when.a,when.b,i,j,x,y))
        expected.append((t.a+1,t.b,n,(-n)%3,2,2))
        nxt=t+Aff(d,2)
        act=[]
        while t<nxt:
            ep,ip=instantaneous(f,-1)
            events.extend((t.a,t.b,*e) for e in ep)
            act.extend(((t-Z[-1]).a,(t-Z[-1]).b,*i)for i in ip)
            old=f;h,f,num=tick(f,3,-1);steps+=1
            assert sum(num)==len(ip) and steps<100
            def tr(z):return sum(x==3 for x in z[2][:3])
            assert old[2].count(3)==f[2].count(3)==2
            assert tr(f)-tr(old)==sum((x==1 and y==3)-(x==3 and y==1)for i,j,x,y in ep)
            t+=h
        assert t==nxt
        assert act==[(0,0,n,(-n)%3,'3'),(1,0,n,(-n)%3,'C')]
        a,b=move(a),move(b)
        # In the new frame the next actor becomes (0,0).
        m,X,C=f;pi=[(i+n+1)%3 for i in range(3)]+[3+(i-n-1)%3 for i in range(3)]
        assert (m,tuple(mod(X[i]-X[pi[3]],m)for i in pi),tuple(C[i]for i in pi))==formal(a,b)
    assert sorted(events)==sorted(expected),(events,expected)
    return steps
if __name__=='__main__':
    print(check((5,4,4),(5,4,4)))
    print(check((7,8,6),(7,8,6)))

def unpack(a,b):
    out=[]
    for j in range(3):
        d,p,r=local(a,b)
        assert d-p==b[1] and d-r==a[1]
        out.append((d,p,r));a,b=move(a),move(b)
    return list(zip(*out))
def restore(d,h):
    # h at j is q_{31}-z_j (or q_{13}-z_j). This is for verification only.
    v,u,w=[i-j for i,j in zip(d,h)]
    return (u-1,v,w-2)
def calc(m):
    grid=[plus((1+2*i,2+2*j,m-3-2*(i+j)),48) for i in range(7) for j in range(7)if 2*(i+j)<=m-5]
    table=[];counts=defaultdict(Counter)
    for a,b in product(grid,repeat=2):
        steps=check(a,b)
        d,p,r=unpack(a,b);M=sum(d)-4
        assert M==sum(a)==sum(b)
        assert restore(d,p)==b and restore(d,r)==a
        sums=M+2-d[2],M+2-d[1],M-d[0]
        assert sums==tuple(i+j for i,j in zip(a,b))
        # Unambiguous slots. Mixed offsets, unlike physical gaps, do not grow with k.
        assert 2*max(abs(v) for v in p+r)<min(d)
        unordered=tuple(tuple(sorted(y))for y in zip(p,r))
        Y=p[1] # actor A0 at the first 3, A2 carries 31 at epoch 1
        for label,key in [('D',d),('D_Y',(d,Y)),('D_Eboth',(d,unordered)),('D_Y_Eboth',(d,Y,unordered)),('D_Y_13',(d,Y,r)),('D_13',(d,r)),('D_31',(d,p)),('D_signed',(d,tuple(x-y for x,y in zip(p,r))))]:
            counts[label][key]+=1
        table.append((M,*a,*b,*d,*p,*r,Y,steps))
    total=len(table)
    report=[]
    for name,c in counts.items():
        assert sum(c.values())==total
        report.append((m+144,name,total,len(c),sum(x==1 for x in c.values()),max(c.values()),format(sum(x*math.log2(x)for x in c.values())/total,'.8f')))
    return table,report
def run():
    allrows=[];report=[]
    for m in [13,15,17]:
        table,summary=calc(m)
        allrows.extend(table);report.extend(summary)
    write('shapes','m uA vA wA uB vB wB delta0 delta1 delta2 p0 p1 p2 r0 r1 r2 Y2_slot1 steps',allrows)
    write('identification','m channels starts classes singletons max_class conditional_bits',report)
    print('rotating shape templates',len(allrows),'unique',len(set(allrows)))
    assert len(allrows)==1450
    audit=[]
    with open('inputs/back.csv')as f:
        for w in csv.DictReader(f):
            a,b=(tuple(map(int,w[key].split()))for key in ('A_gaps','B_gaps'))
            steps=check(a,b);ds,p,r=unpack(a,b)
            assert restore(ds,p)==b and restore(ds,r)==a
            audit.append((w['word'],w['actor'],ds[0],p[0],r[0],steps))
    write('rotating','word actor delta offset31 offset13 steps',audit)
    print('previous cuts checked at each of the three actors',len(audit))
if __name__=='__main__':run()
