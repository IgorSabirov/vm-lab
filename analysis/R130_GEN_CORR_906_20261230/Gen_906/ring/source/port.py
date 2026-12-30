"""Independent list-of-port-identities dynamics, no imports from original projects.
All arithmetic for tests is exact. t=0 is the first input of I on the chosen ray."""
from pathlib import Path
import csv,sys,itertools
from collections import Counter
id3=(0,1,2,3); S=(0,2,1,3); C=(0,2,3,1); R=(0,3,1,2)
rules={'F':(id3,id3),'Y':(id3,S),'V':(id3,C),'X':(S,id3),'S':(S,S),'G':(S,C)}
def inv(f):return tuple(f.index(i) for i in range(4))
def word(w):
    c={}; z=[];a=b=0
    for m in w:
        i=j=None
        if m&5:
            i=a; a+=1;c[i]=(m&1)+2*bool(m&4)
        if m&10:
            b+=1;j=-b;c[j]=bool(m&2)+2*bool(m&8)
        z.append((i,j))
    return z,c
def coinc(z):return {i for a,b in z if a!=None and b!=None for i in (a,b)}
def colour(z,c,r):
    u=coinc(z)
    return {j:r[j in u][v] for j,v in c.items()}
def shift(z,s):return [(z[(i+s)%len(z)][0],b) for i,(_,b) in enumerate(z)]
def rewrite(z,c,s):
    # counters order: outgoing split, incoming split, outgoing merge, incoming merge
    L=len(z); out=1 if s==1 else 2
    join={};passers=[];cnt=[0]*4
    for i,(a,b) in enumerate(z):
        d,e=z[(i+1)%L]
        if a!=None and b==None and d==None and e!=None and c[a]==c[e]==1:join[i]=(a,e)
        if a==None and b!=None and d!=None and e==None and c[b]==c[d]==2:join[i]=(d,b)
    y=[]
    for i,(a,b) in enumerate(z):
        if (i-1)%L in join:continue
        if i in join:
            h,k=join[i];y.append((h,k)); incoming=c[h]!=out
            cnt[2+incoming]+=1
            if incoming:passers.append((h,k))
        elif a!=None and b!=None:
            if c[a]==c[b]!=3:
                incoming=c[a]!=out;cnt[incoming]+=1
                sep=[(a,None),(None,b)]
                y.extend(sep if c[a]==1 else sep[::-1])
                if not incoming:passers.append((a,b))
            else:
                y.append((a,b));passers.append((a,b))
        else:y.append((a,b))
    return y,passers,cnt
def table(dst,name,header,rows):
    with (dst/(name+'.csv')).open('w') as f:
        t=csv.writer(f,lineterminator='\n');t.writerow(header.split());t.writerows(rows)
def classify(dst):
    perms=[(0,)+p for p in itertools.permutations((1,2,3))]
    # all 16 inputs incl. C and all 256 oriented 2-site inputs incl. 84
    configs=[word(w) for n in (1,2) for w in itertools.product(range(16),repeat=n)]
    rows=[]
    for a,b in itertools.product(perms,repeat=2):
        u,v=inv(a),inv(b);bad=[]
        for s in (1,-1):
            n=0
            for z,c in configs:
                y,e,_=rewrite(z,c,s)
                U=coinc(z if s==1 else y)
                P={i for pair in e for i in pair}
                n+=sum((v if j in U else u)[x]!=(v if j in P else u)[x] for j,x in c.items())
            bad.append(n)
        r=u[2]==v[2]
        assert r==(bad[0]==0)==(bad[1]==0)
        rows.append([''.join(map(str,f[1:])) for f in (a,b)]+[next((k for k,d in rules.items()if d==(a,b)),''),u[2],v[2],int(r),*bad])
    assert sum(x[5] for x in rows)==12
    assert [x[2] for x in rows if x[0]=='213' and x[5]]==['S','G']
    table(dst,'permutations','single contact control pre_s2 pre_c2 compatible mismatched_ports_plus mismatched_ports_minus',rows)
def frombits(s,t,x,u,y,co0):
    # Inputs: tick numbers of first two E of this carrier and high bit at each.
    # co0 is used only on the negative ray, before undoing first L.
    assert u>t
    if s==1:
        j={(0,1):1,(1,1):2,(1,0):3}[x,y]
        if t==0:return j
        k=R[j]
        return S[k] if (t-1)%2 else k
    if x==0:
        assert y==1
        j=1
    else:
        j=2 if y==((u-t-1)%2) else 3
    k=S[j] if t%2 else j
    return (C if co0 else S)[k]
def test_one(z,c,s,steps=0):
    co0=coinc(z);orig=c;records={i:[] for i in c}
    if s<0:
        c=colour(z,c,(S,R));z=shift(z,-1)
    last=c; ncheck=nswitch=0
    for t in range(128):
        y,ep,cnt=rewrite(z,c,s)
        e={j for pair in ep for j in pair}
        if s==1 and t:
            ncheck+=len(c);nswitch+=len(e^coinc(z))
            assert all(last[i]==(R if i in e else S)[v] for i,v in c.items())
        for i in e:
            l=records[i]
            if len(l)<2:
                l.append((t,c[i]//2))
                if len(l)==1:
                    v=c[i]
                    if s==1:
                        if t:v=R[v]
                        if t and (t-1)%2:v=S[v]
                    else:
                        if t%2:v=S[v]
                        v=(C if i in co0 else S)[v]
                    assert v==orig[i]
                if len(l)==2:
                    assert frombits(s,*l[0],*l[1],i in co0)==orig[i]
        if s==1:
            last=c;z=shift(y,1);c=colour(z,last,(S,C))
        else:
            z=shift(y,-1);last=c;c=colour(y,last,(S,R))
            ncheck+=len(c);nswitch+=len(e^coinc(y))
            assert all(c[i]==(R if i in e else S)[v] for i,v in last.items())
        if t+1>=steps and min(map(len,records.values()))==2:
            return records,ncheck,nswitch
    raise RuntimeError((z,c,s))
def small(dst):
    rows=[];seeds=[]
    for s in (1,-1):
        for n in range(1,5):
            N=M=L=U=V=W=0;words=0
            for w in itertools.product(range(16),repeat=n):
                if not any(m&5 for m in w) or not any(m&10 for m in w):continue
                z,c=word(w)
                rec,r,d=test_one(z,c,s)
                N+=1;M+=len(c);U+=r;V+=d
                L=max(L,max(v[0][0] for v in rec.values()));W=max(W,max(v[1][0] for v in rec.values()))
                if n==1:seeds.append([format(w[0],'X'),s,*rec[0][0],*rec[0][1],*rec[-1][0],*rec[-1][1]])
            assert N==(4**n-1)**2
            rows.append([s,n,N,M,L,W,U,V,0]);print(rows[-1],flush=True)
    table(dst,'probe','sign length words carriers latest_first latest_second transitions_checked changed_switches errors',rows)
    table(dst,'one_site','mask sign tA1 xA1 tA2 xA2 tB1 xB1 tB2 xB2',seeds)
def family(dst):
    rows=[]
    for d in range(1,6):
        outcomes=set()
        for p in itertools.product((1,5),repeat=2*d):
            w=sum(([1,x,y,7,11] for x,y in zip(p[::2],p[1::2])),[])
            z,c=word(w);rec,r,h=test_one(z,c,1)
            seq=[rec[5*j+i][0] for j in range(d) for i in (1,2)]
            assert [t for t,x in seq]==[2,3]*d
            b=tuple(x for t,x in seq)
            assert all(x==(m==1)for x,m in zip(b,p));outcomes.add(b)
        assert len(outcomes)==4**d
        rows.append([d,4**d,len(outcomes),2*d,2,3])
    table(dst,'hidden_probe','d inputs distinct_bits bits t_x t_y',rows)
if __name__=='__main__':
    assert __debug__
    out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
    classify(out);small(out);family(out)
