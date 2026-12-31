"""Reproduce the two legal writes after waiting a multiple of 72 steps."""
import cmath,csv,math,sys,statistics
from pathlib import Path
from collections import Counter
from functools import lru_cache
from bisect import bisect_left
root=Path(sys.argv[1])
out=Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).parent
out.mkdir(exist_ok=True,parents=True)
P=72
def canon(w):return min(w[j:]+w[:j] for j in range(len(w)))
def L(w,s):
    t=(0,4,0,0,5,1) if s>0 else (0,5,0,0,1,4)
    def sub(v):
        a,b=v&5,(v>>1)&5
        z=t if a and b else (0,4,0,0,1,5)
        return z[a]+2*z[b]
    return bytes(map(sub,w))
def Q(w,s):return bytes((w[(j+s)%len(w)]&5)|(c&10) for j,c in enumerate(w))
def step(w,s,edit=None):
    if s<0:w=Q(w,s)
    if (w[-1],w[0]) in ((1,2),(8,4)):w=w[-1:]+w[:-1]
    u=bytearray();j=e=0
    while j<len(w):
        a=w[j]; b=w[(j+1)%len(w)]
        if (a,b)==(1,2): u.append(3);j+=2;e+=s<0
        elif (a,b)==(8,4):u.append(12);j+=2;e+=s>0
        elif a==3:u.extend([1,2]);j+=1;e+=s>0
        elif a==12:u.extend([8,4]);j+=1;e+=s<0
        else:u.append(a);j+=1;e+=bool(a&5 and a&10)
    if s>0:u=Q(u,s)
    z=canon(bytes(u));v=L(z,s)
    if edit:
        j,name=edit;mask=5 if name=='A' else 10
        assert z[j]&5 and z[j]&10 and ((z[j]&mask)==mask)!=((v[j]&mask)==mask)
        free=L(bytes([z[j]&mask]),s)[0]
        v=v[:j]+bytes([(v[j]&~mask)|free])+v[j+1:]
    return canon(v),e,s*(len(v)-len(w))
def decode(x):return bytes(int(t,16) for t in x)
def section(x,s):return canon(L(decode(x),1) if s>0 else decode(x))
@lru_cache(None)
def orbit(w,s):
    start=w;X=[];E=[];D=[]
    for j in range(P):
        X.append(w)
        w,e,d=step(w,s)
        E.append(e);D.append(d)
    assert w==start
    return X,E,D
def field(r,tape):
    z=0j
    for d in tape:z=r*z+(r-1)*d/2
    return z
def corr(a):return tuple(sum(x*y for x,y in zip(a,a[k:])) for k in range(len(a)))
def pad(a,n):return (0,)*(n-len(a))+a
def poly(f,b):
    # z0/B=f[-1], beta/B=F/(1-R), Zbase/B=b(r), B=(r-1)/2.
    # Coefficients in descending order. b includes the trigger.
    L=len(b)-1
    # (1-R)*A/B = r^L*((1-R)*f[-1]-F)
    a=tuple(x-y for x,y in zip((-f[-1],)+(0,)*(P-1)+(f[-1],),(0,)+f))+(0,)*L
    # (1-R)*C/B = (1-R)*b-A*(1-R)/B
    c=tuple(x-y-v for x,y,v in zip(pad(b,len(a)),b+(0,)*P,a))
    return a,c
@lru_cache(None)
def circle(f,b,s):
    r=cmath.exp(-1j*s);R=cmath.exp(-1j*s*P);L=len(b)-1
    z0=field(r,[f[-1]])
    beta=field(r,f)/(1-R)
    A=r**L*(z0-beta); base=field(r,b);C=base-A
    for n in (1,2):
        direct=field(r,(f[-1],)+n*f+b[1:])
        assert abs(direct-(C+A*R**n))<1e-12
    a,c=poly(f,b)
    assert abs(field(r,a)/(1-R)-A)<1e-12 and abs(field(r,c)/(1-R)-C)<1e-12
    match=corr(a)==corr(c)
    assert match==(abs(abs(A)-abs(C))<1e-11)
    assert abs(A)>0 and abs(C)>0
    return (0. if match else abs(abs(A)-abs(C))),A,C,abs(base),match
def get(r,w):
    s=int(r['s']);h=int(r['trigger']);assert w['dir']=='-1'
    X,E,D=orbit(section(w['postL'],s),s);Y,e,d=orbit(section(w['alt'],s),s)
    assert E==e and next(j for j in range(P) if d[j]!=D[j])==h
    u=h+1;y=Y[u]
    assert y==decode(r['post0'])
    f=tuple(d[(u+j)%P]-D[(u+j)%P] for j in range(P))
    assert f==tuple(int(a)-int(b) for a,b in zip(r['d_live'],r['d_template']))
    t,p,A,g,q,B=r['position_plan'].split(':');t,p,g,q=map(int,(t,p,g,q))
    edits={t:(p,A),t+g:(q,B)}
    b=[f[-1]]
    for j in range(1,t+g+1):
        y,ei,di=step(y,s,edits.get(j))
        assert ei==E[(u+j-1)%P]
        b.append(di-D[(u+j-1)%P])
    assert y==X[(u+t+g)%P] and y==canon(decode(r['post2']))
    key=(f,tuple(b),s)
    Z=circle(*key)
    assert abs(Z[3]-float(r['field_end']))<5.1e-11
    return key
def closest(grid,n,A,C,s):
    target=cmath.phase(-C/A)
    j=bisect_left(grid,(target,-1));keys=[grid[j%len(grid)][1],grid[j-1][1]]
    return min((abs(C+A*cmath.exp(-1j*s*P*k)),k) for k in keys)
if __name__=='__main__':
    with (root/'JointWrites_906/synch/witness_pair.csv').open() as f:W=list(csv.DictReader(f))
    with (root/'build/control/recovery.csv').open() as f:V=list(csv.DictReader(f))
    assert len(V)==19944 and len(W)==9972
    seq={s:[] for s in (-1,1)};ids={}
    for r in V:
        i=int(r['id']);s=int(r['s']);key=get(r,W[i-1])
        seq[s].append(key);ids.setdefault(key,i)
    rows=[];lim=[];details=[];common=[]
    for s,ks in seq.items():
        assert len(ks)==9972
        freq=Counter(ks);cs={k:circle(*k) for k in freq}
        print(s,len(freq),len(set(k[0] for k in freq)),Counter(z[4] for z in map(cs.get,ks)),flush=True)
        for k,m in freq.items():
            l,a,c,v,match=cs[k]
            lim.append([s,ids[k],m,len(k[1])-1,l,abs(a),abs(c),v,int(match)])
        for n in [0,1,10,100,1000,10000,100000,-1]:
            if n>=0:
                grid=sorted((cmath.phase(cmath.exp(-1j*s*P*j)),j) for j in range(n+1))
                best={k:closest(grid,n,z[1],z[2],s) for k,z in cs.items()}
            else:best={k:(z[0],-1) for k,z in cs.items()}
            values=[best[k][0] for k in ks]
            row=[s,n,len(values),min(values),statistics.median(values),max(values),sum(v<.01 for v in values),sum(v<.001 for v in values),sum(v<1e-4 for v in values),sum(v<1e-5 for v in values)]
            rows.append(row);print(row,flush=True)
            if n in [1000,100000]:
                for k,m in freq.items():
                    v,j=best[k];details.append([s,ids[k],m,n,j,v])
    for name,h,ls in [('summary','sign max_wait_72 rows min median max below1e-2 below1e-3 below1e-4 below1e-5',rows),('circles','sign first_id count steps_to_correction infimum radius abs_center original matched',lim),('details','sign first_id count max_wait_72 best_wait_72 best_residual',details)]:
        with (out/(name+'.csv')).open('w') as st:
            z=csv.writer(st,lineterminator='\n');z.writerow(h.split());z.writerows(ls)
