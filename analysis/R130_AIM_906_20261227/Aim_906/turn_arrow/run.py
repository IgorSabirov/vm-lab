"""R130. Direction from one unlabelled sequence. No start catalogue in the classifiers.
Run python3 -B run.py PATH_TO_Triple_906 OUT. Python 3.10+, stdlib.
"""
import csv,gzip,io,itertools as its,sys
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path
assert __debug__
base=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
sys.path.insert(0,str(base/'base/code'))
import core as C, r130_reference as R
def save(name,head,rows):
    with (out/(name+'.csv')).open('w',newline='') as fh:
        wr=csv.writer(fh,lineterminator='\n');wr.writerow(head.split());wr.writerows(rows)
def cy(s):return min(s[i:]+s[:i]for i in range(len(s)))
def fmt(w):return ''.join('0123456789ABCDEF'[x]for x in w)
def N(w):return bytes((x&5==5)+2*(x&10==10)for x in w)
def sq(n):return bytes(a&1|b&2 for a,b in zip(n,n[1:]+n[:1]))
def qn(n):return bytes(a&2|b&1 for a,b in zip(n,n[1:]+n[:1]))
def ports(n):return n.translate(PERM)
PERM=bytes.maketrans(bytes(range(4)),bytes([0,2,1,3]))
R2=bytes.maketrans(bytes(range(16)),bytes(int(f'{i:04b}'[::-1],2) for i in range(16)))
SK=bytes.maketrans(bytes(range(64)),bytes((i>>3)+8*(i&7) for i in range(64)))
@lru_cache(60000)
def gaps(n):
    hits=[i for i,k in enumerate(n)if k]
    return tuple((n[i],j-i-1)for i,j in zip(hits,hits[1:]+[len(n)+hits[0]]))if hits else ()
@lru_cache(60000)
def compatible(n,m):
    # Full feasibility, over all starting states with this neutral observation. No charge priors.
    if max(len(n),len(m))>2*min(len(n),len(m)):return False
    return compatible_gaps(gaps(n),gaps(sq(m)))
@lru_cache(60000)
def compatible_gaps(a,b):
    if len(a)!=len(b):return False
    if not a:return True
    return any(all(u==v and max(h,j)<=2*min(h,j)for (u,h),(v,j)in zip(a,b[k:]+b[:k]))for k in range(len(a)))
def K(w):
    L=len(w);s=[]
    for x,y in zip(w,w[1:]+w[:1]):
        a,b=x&3,x&12
        s.append(8*((a!=0)+2*(a==3)+4*(a==1 and y&3==2))+(b!=0)+2*(b==12)+4*(b==8 and y&12==4))
    return cy(bytes(s))
def deg(c):return 2 if c==3 else int(c!=0)
def pop(v):return 4*deg(v>>3)+deg(v&7)
@lru_cache(75000)
def post(k):
    m=len(k);z=[]
    for i,b in enumerate(k):
        if (k[i-1],b)in ((40,8),(5,1)):continue
        if (b,k[(i+1)%m])in ((40,8),(5,1)):z.append(8 if b==40 else 2)
        elif b in (24,3):z.extend([4,4] if b==24 else [1,1])
        else:z.append(pop(b))
    return bytes(z)
def possibilities(s,g):
    # s = degrees just before stream, g = target K (paired channels), rotations still unaligned
    t=bytes(map(pop,g));n=len(t)
    for k in range(n):
        r=t[k:]+t[:k]
        for p in range(2 if s[0]>>2==1 else 1):
            for q in range(2 if s[0]&3==1 else 1):
                a=A0=(1 if s[0]>>2==2 else p);b=B0=(1 if s[0]&3==2 else q)
                z=bytearray()
                for h,j in zip(s,r):
                    d=(h>>2)-a;e=(h&3)-b
                    if d not in(0,1)or e not in(0,1):break
                    z.append(a|2*d|4*b|8*e)
                    a=(j>>2)-d;b=(j&3)-e
                    if a not in (0,1)or b not in (0,1):break
                else:
                    if a==A0 and b==B0:yield z
def Kcompatible(k,g):
    s=post(k)
    if len(s)!=len(g):return False
    for z in possibilities(s,g):
        if K(bytes(C.stream(z,1)))!=g: continue
        if K(bytes(C.interact(z)))==k:return True
    return False
def T(x):return cy(bytes(C.interact(x.translate(R2))))
def U(x):return cy(bytes(C.stream(x.translate(R2),1)))
def F(x):return cy(bytes(C.stream(C.interact(x),1)))
def back(x):return cy(bytes(C.interact(C.stream(x,-1))))
def namedcheck(x):
    eps=(1,-1);z=R.named(x)
    t=lambda u:R.interact(R.r2(u),eps)
    u=lambda u:R.transport(R.r2(u),2)
    for op in (t,u):
        assert R.equal(op(op(z)),z)
        assert R.equal(op(R.forward(op(z),eps)),R.backward(z,eps))
def control():
    # Direct truth tables for short sources. For checks with fixed source length the target
    # is allowed arbitrary length in [ceil(n/2), 2n]. Negatives use only lengths 1..3.
    checks=[]
    keys={'N':set(),'K':set()};pairs={'N':set(),'K':set()}
    for n in range(1,4):
        for w in its.product(range(16),repeat=n):
            x=bytes(w);y=F(x)
            assert K(x)==bytes(a*8+b for a,b in C.key(w))
            assert T(T(x))==U(U(x))==cy(x) and T(F(T(x)))==U(F(U(x)))==back(x)
            for name,a,b in [('N',cy(N(x)),cy(N(y))),('K',K(x),K(y))]:
                keys[name].add(a);pairs[name].add((a,b))
    for key,fun in [('N',compatible),('K',Kcompatible)]:
        assert all(fun(a,b)for a,b in pairs[key])
        assert all(fun(a,b)==((a,b) in pairs[key])for a,b in its.product(keys[key],repeat=2))
        checks.append((key,len(keys[key]),len(pairs[key]),len(keys[key])**2))
    print('controls',checks,flush=True)
    save('controls','observe unique_keys possible_pairs_including_long_targets all_queries_n1_3',checks)
def local(n,m):
    # Tracked unique neutral B. The mark is preserved, even if no observer tracks indices.
    i=next(i for i,p in enumerate(n)if p&2)
    j=next(j for j,p in enumerate(m)if p&2)
    assert (n[i]&1)==(m[j-1]&1)
    return (m[j]&1)!=(n[i-1]&1)
def one(x,y,k,g):
    # x->y always arranged in native chronological order only for scoring. A classifier
    # receives a pair in an arbitrary order and tests the same formula both ways.
    assert F(x)==y and back(y)==x
    tx,ty=T(x),T(y);ux,uy=U(x),U(y)
    assert T(tx)==x and U(ux)==x and F(ty)==tx and F(uy)==ux
    assert k==K(x) and g==K(y) and K(x.translate(R2))==cy(k.translate(SK))
    n=N(x);m=N(y)
    assert cy(N(ux))==cy(qn(ports(n)))
    assert len(ux)==len(x)
    assert cy(bytes(i for i in N(tx)if i))==cy(bytes(i for i in ports(n)if i)) if any(n) else not any(N(tx))
    assert compatible(n,m) and len(post(k))==len(y)
    a=not compatible(m,n)
    b=a and not compatible(ports(m),ports(n))
    balance=len(post(g))!=len(x)
    c=balance or not Kcompatible(g,k)
    e=c and (balance or not Kcompatible(cy(g.translate(SK)),cy(k.translate(SK))))
    l=F(y)!=x
    h=l and F(cy(y.translate(R2)))!=cy(x.translate(R2))
    assert (not a or l)and (not b or h)and (not c or l)and (not e or h)
    f=n.count(3);q=sq(n).count(3)
    assert f==sq(m).count(3)
    count=(m.count(3)!=q)
    unique=sum((v>>1)for v in n)==1
    uniqueA=sum((v&1)for v in n)==1
    if unique:assert count==local(n,m)
    assert not count or a
    return (count,a,b,balance,c,e,l,h),unique,uniqueA
def main():
    heads='coincidence N N_unmarked balance K K_unmarked mask mask_unmarked'.split()
    totals=Counter();window=Counter();wins=Counter();samples={};traces=0
    with gzip.open(base/'base/data/named.csv.gz','rt')as fh,gzip.GzipFile(str(out/'by_start.csv.gz'),'wb',mtime=0)as gz,io.TextIOWrapper(gz,newline='')as dest:
        wr=csv.writer(dest,lineterminator='\n')
        wr.writerow(['Z','sign']+heads+['unique_B','unique_both'])
        reader=csv.DictReader(fh)
        for seed,sub in its.groupby(reader,key=lambda row:row['Z']):
            traces+=1
            native=bytes(C.read(seed));namedcheck(native)
            both=Counter()
            for sign,S in its.groupby(sub,key=lambda row:int(row['t'])>0):
                d=1 if sign else -1;prev=native
                first=[0]*len(heads);bits=[0]*len(heads)
                for j,row in enumerate(S,1):
                    assert j==abs(int(row['t']))
                    nxt=bytes(C.read(row['mask']));pk=bytes(map(int,row['Kprev'].split('.')));nk=bytes(map(int,row['K'].split('.')))
                    x,y,k,g=(prev,nxt,pk,nk)if d==1 else(nxt,prev,nk,pk)
                    vals,u,v=one(x,y,k,g)
                    for i,ok in enumerate(vals):
                        col=heads[i];totals[d,'all',col]+=ok
                        if u:totals[d,'one_B',col]+=ok
                        if u and v:totals[d,'one_each',col]+=ok
                        if ok:
                            bits[i]|=1<<(j-1)
                            if not first[i]:first[i]=j
                            both[col]=1
                        if (col,ok) not in samples:samples[col,ok]=[col,int(ok),seed,d,j,fmt(x),fmt(y)]
                    for slot,flag in [('all',True),('one_B',u),('one_each',u and v)]:
                        totals[d,slot,'num']+=flag
                    prev=nxt
                assert j==8
                for i,col in enumerate(heads):window[d,col,first[i]]+=1
                wr.writerow([seed,d,*bits,int(u),int(u and v)])
            for col in heads:wins[col]+=both[col]
            if traces%5000==0:print('traces',traces,flush=True)
    assert traces==19798
    res=[];wind=[]
    for d in(1,-1):
        for slot in ('all','one_B','one_each'):
            for col in heads:
                n=totals[d,slot,'num'];z=totals[d,slot,col]
                res.append([d,slot,col,n,z,n-z])
                if slot=='all':
                    wind.append([d,col,*[window[d,col,j]for j in range(9)]])
    for d in(1,-1):assert totals[d,'all','num']==19798*8
    save('transitions','sign group observable total certifies ambiguous_or_abstain',res)
    save('first','sign observable none step1 step2 step3 step4 step5 step6 step7 step8',wind)
    save('symmetric','observable sequences certified_by_some_step no_certificate',[(a,traces,wins[a],traces-wins[a])for a in heads])
    save('examples','observable certifies start branch depth earlier later',list(samples.values()))
    print('pass',traces,wins,flush=True)
if __name__=='__main__':control();main()

def names_extra():
    # F(X)=F^{-1}(X) on a reversible orbit is equivalent to period dividing two
    # on the entire orbit. Mask projection can only create new such coincidences.
    specials=[];rows=[]
    with gzip.open(out/'by_start.csv.gz','rt')as f:
        data=list(csv.DictReader(f))
    assert len(data)==39596
    for a in data:
        assert int(a['mask'])in (0,255)
        if a['sign']=='-1' or int(a['mask']):continue
        z=R.named(C.read(a['Z']));p=R.forward(z,(1,-1));q=R.backward(z,(1,-1))
        assert cy(R.word(p))==cy(R.word(q))
        specials.append([a['Z'],fmt(cy(R.word(p))),int(R.equal(z,p)),int(R.equal(p,q))])
    save('name_exceptions','Z next_mask named_fixed named_period_le_two',specials)
    named_blind=sum(r[-1]for r in specials)
    print('exceptional masked starts',specials,'named ambiguous',named_blind,flush=True)
    for d in ['1','-1']:
        rows.append([d,158384,158384-8*named_blind,8*named_blind])
    save('named','sign total distinct ambiguous',rows)
if __name__=='__main__':names_extra()
def small_truth():
    counts=Counter();totals=[];examples={}
    for n in range(1,5):
        for source in its.product(range(16),repeat=n):
            a=bytes(source)
            if cy(a)!=a:continue
            b=F(a)
            k,g=K(a),K(b)
            p,q=N(a),N(b)
            possible=Kcompatible(g,k)
            if F(b)!=a and possible:examples.setdefault(n,[n,fmt(a),fmt(b),fmt(F(b))])
            counts[n,'total']+=1
            counts[n,'N']+=int(not compatible(q,p))
            counts[n,'balance']+=int(len(post(g))!=n)
            counts[n,'K']+=int(not possible)
            counts[n,'mask']+=int(F(b)!=a)
        totals.append([n,*[counts[n,k]for k in ('total','N','balance','K','mask')]])
    save('small','n rings N balance K mask',totals)
    save('small_exceptions','n mask0 mask1 mask2',list(examples.values()))
    print('small truth',totals,'examples',examples,flush=True)
if __name__=='__main__':small_truth()
