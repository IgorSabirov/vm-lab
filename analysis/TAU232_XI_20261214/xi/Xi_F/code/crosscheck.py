"""Second formulation. Particle paths on oriented edges with an inserted midpoint.
No import of primary code. An entire return to invisible states is built on each orbit."""
import sys,csv,itertools as it,math,collections as co
from pathlib import Path
D=Path(sys.argv[1]);out=D/'comparison.csv'
records=[]
def read(n):
    with (D/(n+'.csv')).open() as f:return list(csv.DictReader(f))
def eq(case,idx,want,got):
    flag=want==got
    records.append([case,str(idx),str(want),str(got),0 if flag else 'mismatch',0,'pass' if flag else 'FAIL'])
    if not flag:raise AssertionError(records[-1])
def keys(n):return list(it.product((0,1),range(n),(1,-1)))
def nxt(k,mask,n):
    part,i,sg=k
    if part:return (0,(i+sg)%n,sg)
    return (1,i,-sg if i in mask else sg)
def advance(X,M,n):return {nxt(k,M,n):w for k,w in X.items()}
def bits(b):return {i for i,j in enumerate(b) if j=='1'}
def encoding(z):
    raw=[]
    for (q,i,w),val in z.items():
        a=i if not q else i^2
        slot=(w>0) if not q else (w<0)
        raw.append((q*8+2*a+slot,val))
    return ''.join('+' if val>0 else '-' for j,val in sorted(raw))
def decode(u):
    return {k:(1 if u[idx]=='+' else -1) for k,idx in ORDER.items()}
ORDER={(q,i,w):q*8+2*(i if not q else i^2)+int((w>0) if not q else (w<0)) for q,i,w in keys(4)}
def proj(z):
    return tuple(z[q,i,1]+z[q,i,-1] for q in (0,1) for i in (range(4) if not q else [2,3,0,1]))
def loop(a):
    return any(a) and all(a[i]==-a[4+i] and a[i]==-a[i^2] for i in range(4))
def state(r):
    z={k:-k[2] for k in keys(4)}
    if r=='1111':z={k:w*(-1)**(k[0]+k[1]) for k,w in z.items()}
    return z
def tr(z,M,k):
    for t in range(k):z=advance(z,M,4)
    return z
def word(t):return ''.join(map(str,t))
def flip(b):return ''.join('01'[i in b] for i in range(4))
def orbit(p):
    left=set(p);lengths=[]
    while left:
        i=next(iter(left));k=0
        while i in left:left.remove(i);i=p[i];k+=1
        lengths.append(k)
    return lengths
words=[word(b) for b in it.product((0,1),repeat=4)]
L={w:math.lcm(*orbit({k:nxt(k,bits(w),4) for k in keys(4)})) for w in words}
for q in read('P0'):
    R,b=q['reference'],q['rule']
    Ys=[proj(tr(state(R),bits(b),t)) for t in range(L[b])]
    eq('P0',R+'/'+b,int(q['response']),int(any(loop(Ys[i-1]) and loop(a) for i,a in enumerate(Ys))))
for q in read('P2'):
    x,y=q['first'],q['second']
    z=tr(state('0000'),bits(x),int(q['switch']));z0=proj(z)
    val='inf'
    for t in range(L[y]):
        z=advance(z,bits(y),4)
        if not (loop(proj(z)) if int(q['relaxed']) else proj(z)==z0):
            val=str(t);break
    eq('P2',x+'/'+y+'/'+q['switch']+'/'+q['relaxed'],q['length'],val)
for q in read('P6'):
    b=q['modified'];h=tr(state(q['base']),bits(q['initial']),int(q['t']))
    assert encoding(h)==q['state']
    good=all(h[nxt(k,bits(b),4)]==h[k] for k in keys(4))
    stable=all(proj(tr(h,bits(b),i))==proj(h) for i in range(1,L[b]+1))
    eq('P6',q['initial']+'/'+q['t']+'/'+b,[int(q[k]) for k in ('visible','stationary','stationary_visible')],[int(any(proj(h))),int(good),int(stable)])
HH={encoding(state(r)):(r,1) for r in ('0000','1111')}
def minus(u):return u.translate(str.maketrans('+-','-+'))
HH.update({minus(k):(r,-1) for k,(r,s) in HH.items()})
def bisect(b,h,pure=False):
    images=[encoding(tr(h,bits(b),i)) for i in range(1,L[b]+1)]
    if pure:take=[i for i,v in enumerate(images,1) if v in HH]
    else:take=[i for i,v in enumerate(images,1) if all(j!=k for j,k in zip(v[::2],v[1::2]))]
    i=take[0];j=(take+[(L[b]+i)])[1]
    return i,images[i-1],j-i,images[(j-1)%L[b]]
for q in read('P3'):
    u=q['rule'];r=q['start']
    a,x,b,y=bisect(u,state(r),True)
    eq('P3',u+'/'+r,[int(q['t1']),q['line1'],int(q['sign1']),int(q['t2']),q['line2'],int(q['sign2'])],[a,*HH[x],b,*HH[y]])
for q in read('P4'):
    u=q['rule'];r=q['start']
    a,x,b,y=bisect(u,decode(r))
    eq('P4',u+'/'+r,[int(q['t1']),q['image'],int(q['t2']),q['second']],[a,x,b,y])
for n in (4,16):
    r=read('P1_'+str(n));dom=list(r[0])[3:]
    def act(s,u):return ''.join(u[i] for i in s)
    group=[[(i+j*d)%4 for j in range(4)] for d in [1,-1] for i in range(4)]
    seen=set();left=set(dom);expected=1
    while left:
        b=next(iter(left));left-={act(g,b) for g in group}
        expected*=sum(all(act(g,y)==y for g in group if act(g,b)==b) for y in dom)
    for q in r:
        assert all(q[act(g,b)]==act(g,q[b]) for g in group for b in dom)
        assert len({q[b] for b in dom})==n if int(q['bijective']) else len({q[b] for b in dom})<n
        assert all(q[q[b]]==b for b in dom)==bool(int(q['involution']))
        seen.add(tuple(q[b] for b in dom))
    eq('P1',n,expected,len(seen))
for q in read('P6h'):
    H=decode(q['contrast']);ans=[]
    for i in range(4):
        z=H.copy();W=set()
        for t in range(16):
            z=advance(z,{i},4)
            if not any(proj(z)):continue
            for j in range(4):
                if all(z[k]==z[nxt(k,{i}^{j},4)] for k in z): W.add(j)
        ans.append(' '.join(map(str,sorted(W))))
    eq('P6h',q['contrast'],[q['w'+str(i)] for i in range(4)],ans)
# Second ring implementation. Use a single walk around U_v. Its powers are rotations.
ring=[]
for n in range(3,33):
    v=0
    k=(0,0,1);walk=[]
    for i in range(4*n):walk.append(k);k=nxt(k,{v},n)
    assert len(set(walk))==4*n and k==walk[0]
    h=[k[2] for k in walk];best=[(4*n+1,[]) for _ in range(n)]
    pairs=0
    for t in range(1,4*n+1):
        x=dict(zip(walk,h[-t:]+h[:-t]))
        if all(x[q,i,1]+x[q,i,-1]==0 for q in (0,1) for i in range(n)):continue
        for j in range(n):
            pairs+=1
            err=sum(x[k]!=x[nxt(k,{v}^{j},n)] for k in walk)
            if err<best[j][0]:best[j]=(err,[])
            if err==best[j][0]:best[j][1].append(t)
    for j,(err,ts) in enumerate(best):
        ring.append([n,j,err,4*n,err/(4*n),' '.join(map(str,ts))])
    for q in read('P7'):
        if int(q['n'])!=n:continue
        a=int(q['vertex']);val=min(x[0] for x in best)
        ts=sorted((t,(j+a)%n) for j,(e,times) in enumerate(best) for t in times if e==val)
        eq('P7',f'{n}/{a}',[int(q['minimum_mismatches']),int(q['visible_pairs']),q['times_sites']],[val,pairs,' '.join(f'{t}/{j}' for t,j in ts)])
with (D/'gaps.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['n','w_from_zero','errors','size','fraction','times']);w.writerows(ring)
print('distance errors by n',[(n,sorted({row[2] for row in ring if row[0]==n and row[1]})) for n in range(3,11)])
with out.open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['claim_id','key','primary','independent','absolute_error','tolerance','status']);w.writerows(records)
print('Exact checks',len(records),co.Counter(r[0] for r in records))
