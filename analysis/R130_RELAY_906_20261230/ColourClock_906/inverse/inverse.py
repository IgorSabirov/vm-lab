"""G inverse inference. Only the observation generator uses hidden colours."""
from collections import defaultdict,deque
from itertools import product
from functools import lru_cache
from dense import parse, step, Q

def ca(m):
    return (m & 1) + (m >> 1 & 2)
def cb(m):
    return ca(m >> 1)
def strip(word):
    return ''.join(str(bool(int(c,16)&5)+2*bool(int(c,16)&10)) for c in word)
def hidden(word):
    return tuple(f(int(x,16)) for f in (ca,cb) for x in word if f(int(x,16)))
def pack(geom,cols):
    a,b=0,geom.count('1')+geom.count('3')
    out=''
    for ch in geom:
        m=int(ch); x=0
        for i in (0,1):
            if m>>i & 1:
                u=cols[(a,b)[i]]
                x|=((u&1)+((u&2)<<1))<<i
        a+=m&1;b+=m>>1
        out+=format(x,'X')
    return out

def generate(word,sign,ticks):
    z=parse(word);p=sum(a!=None for _,a,b in z)
    H={};O={};events=[];colours={}
    for t in range(ticks):
        pre,z=step(z,sign)
        for i,(m,a,b) in enumerate(pre):
            n,c,d=pre[(i+1)%len(pre)]
            if a!=None and b!=None:
                if m==(12 if sign==1 else 3):
                    H[t+1,a,p+b]=1; continue
                k=t,a,p+b
                if m==(3 if sign==1 else 12): O[k]=1
                colours[k]=ca(m),cb(m)
            elif (m,n) in ((1,2),(8,4)):
                x,y=(a,p+d) if m==1 else (c,p+b)
                if (m==8)==(sign==1):
                    k=t,x,y; H[k]=-1; colours[k]=(2,2) if m==8 else (1,1)
                else:
                    O[t-1,x,y]=-1;continue
            else: continue
            events.append(k)
    return tuple(sorted(events)),(H,O,colours)

ID,SIG,TAU,REV=(1,2,3),(2,1,3),(2,3,1),(3,1,2)
def comp(f,g):
    return tuple(f[c-1] for c in g)

def phases(geom,s,events):
    # For each occurrence derive a permutation from the colour at the start.
    p=geom.count('1')+geom.count('3')
    F=[ID if s==1 else REV if ch=='3' else SIG for x in (1,2) for ch in geom if int(ch)&x]
    last=[None]*len(F)
    perm=[]
    for t,i,j in events:
        pair=[]
        for x in (i,j):
            f=F[x];a=last[x]
            if a is None:
                if s==1 and t>0:
                    if (t-1)%2: f=comp(SIG,f)
                    f=comp(TAU,f)
                if s==-1 and t%2: f=comp(SIG,f)
            else:
                assert t>a
                if s==-1: f=comp(REV,f)
                if (t-a-1)%2: f=comp(SIG,f)
                if s==1: f=comp(TAU,f)
            F[x]=f;last[x]=t
            pair.append(f)
        perm.append(tuple(pair))
    return F,perm

def weights(s,prev,next_,x,y):
    if x!=y: return (0,0)
    if s==1: return ((0,1),(-1,-int(next_)),(int(prev),0))[x-1]
    return ((-1,0),(int(prev),1),(0,-int(next_)))[x-1]

def graph(events):
    follow={};last={};active=set()
    for n,(t,i,j) in enumerate(events):
        for x in (i,j):
            if x in last:follow[last[x],x]=n
            last[x]=n
            active.add((t,x))
    idle=[];diamonds=[]
    for n,(t,i,j) in enumerate(events):
        idle.append(tuple((t+d,i) not in active and (t+d,j) not in active for d in (-1,1)))
        u,v=follow.get((n,i)),follow.get((n,j))
        if u is None or v is None: continue
        r=follow.get((u,events[u][2]));w=follow.get((v,events[v][1]))
        assert r==w
        if r is None: continue
        assert events[r][1:]==(events[v][1],events[u][2])
        D=events[r][0]-events[u][0]-events[v][0]+t
        diamonds.append((n,r,D))
    return idle,diamonds

def validate(word,s,ticks):
    events,(H,O,colours)=generate(word,s,ticks)
    _,perm=phases(strip(word),s,events)
    vals=hidden(word)
    idle,diamonds=graph(events)
    for n,k in enumerate(events):
        t,i,j=k
        c=tuple(f[vals[x]-1] for f,x in zip(perm[n],(i,j)))
        assert c==colours[k],(word,s,k,c,colours[k])
        h,o=weights(s,*idle[n],*c)
        if t:assert h==H.get(k,0),(word,s,k,h,H.get(k,0),c,idle[n],events[:10])
        if t+1<ticks:assert o==O.get(k,0),(word,s,k,o,O.get(k,0),c,idle[n],events[:10])
    for i,j,d in diamonds:
        assert O.get(events[i],0)+H.get(events[j],0)==d
    return len(events),len(diamonds)

@lru_cache(maxsize=None)
def relation(arity,pattern,f,g,h,k,s,after,before,D):
    # Encode a mask of allowed ternary tuples, respecting repeated labels.
    rows=0
    for bit,values in enumerate(product(range(3),repeat=arity)):
        i,j,a,b=(values[x] for x in pattern)
        o=weights(s,0,after,f[i],g[j])[1]
        r=weights(s,before,0,h[a],k[b])[0]
        if o+r==D: rows|=1<<bit
    return rows

@lru_cache(maxsize=None)
def row_masks(n):
    allowed=[[0 for _ in range(8)] for _ in range(n)]
    for bit,values in enumerate(product(range(3),repeat=n)):
        for x,y in enumerate(values):
            for d in range(8):
                if d>>y & 1: allowed[x][d]|=1<<bit
    return allowed

def clauses(geom,s,events):
    # First pre-I slice. Only membership in E at t=0 matters.
    z=parse(geom)
    if s==-1: z=Q(z,-1)
    p=geom.count('1')+geom.count('3')
    init=[ID if s==1 else REV if ch=='3' else SIG for x in (1,2) for ch in geom if int(ch)&x]
    hit={(a,b) for t,a,b in events if t==0}
    for i,(m,a,b) in enumerate(z):
        n,c,d=z[(i+1)%len(z)]
        if m==3: x,y=a,p+b
        elif s==1 and (m,n)==(2,1): x,y=c,p+b
        elif s==-1 and (m,n)==(1,2): x,y=a,p+d
        else:continue
        delay=2 if s==1 else 1
        yes=1<<(init[x].index(delay)*3+init[y].index(delay))
        yield (x,y),yes if (((x,y) in hit)!=(m==3)) else 511^yes
    _,perm=phases(geom,s,events)
    for r,d,before,out in boundary(geom,s,events):
        variables=events[r][1:]+(out or ())
        unique=tuple(dict.fromkeys(variables))
        pattern=tuple(unique.index(x) for x in variables)
        extras=tuple(init[x] for x in (out or ()))
        yield unique,bound_mask(len(unique),pattern,*perm[r],s,before,d,extras)
    idle,diamonds=graph(events)
    for i,j,D in diamonds:
        variables=events[i][1:]+events[j][1:]
        unique=tuple(dict.fromkeys(variables))
        pattern=tuple(unique.index(x) for x in variables)
        mask=relation(len(unique),pattern,*perm[i],*perm[j],s,idle[i][1],idle[j][0],D)
        yield unique,mask

def reduce_domains(doms,records):
    records=list(records)
    by=[[] for _ in doms]
    for r,(xs,rows) in enumerate(records):
        for x in xs: by[x].append(r)
    current=list(doms)
    q=deque(range(len(records)));queued=set(q)
    while q:
        r=q.popleft();queued.remove(r)
        xs,rows=records[r]
        allowed=row_masks(len(xs))
        for x,masks in zip(xs,allowed):
            rows &= masks[current[x]]
        if not rows:return None
        for x,masks in zip(xs,allowed):
            if current[x] in (1,2,4):continue
            d=sum(a for a in (1,2,4) if masks[a]&rows)
            if current[x]!=d:
                current[x]=d
                for u in by[x]:
                    if u!=r and u not in queued:
                        q.append(u);queued.add(u)
    return tuple(current)

def seam(geom,observations):
    if set(observations)!={-1,1}: return
    evt=[];ph=[]
    for s in (-1,1):
        events=observations[s][1]
        _,perm=phases(geom,s,events)
        if s==-1:
            evt += [(-t-1,x,y) for t,x,y in reversed(events)]
            ph += perm[::-1]
        else:
            evt += list(events)
            ph += perm
    idle,diamonds=graph(evt)
    for i,j,D in diamonds:
        if not evt[i][0]<0<=evt[j][0]:continue
        variables=evt[i][1:]+evt[j][1:]
        unique=tuple(dict.fromkeys(variables))
        pattern=tuple(unique.index(x) for x in variables)
        mask=relation(len(unique),pattern,*ph[i],*ph[j],1,idle[i][1],idle[j][0],D)
        yield unique,mask

def solve(geom,observations,limit=1000):
    # observations: {s:(ticks,sorted list of (t,i,p+j))}.
    m=geom.count('1')+geom.count('2')+geom.count('3')*2
    rows={}
    for s,(_,events) in observations.items():
        for xs,mask in clauses(geom,s,events):
            rows[xs]=rows.get(xs,-1)&mask
    for xs,mask in seam(geom,observations):
        rows[xs]=rows.get(xs,-1)&mask
    constraints=list(rows.items())
    d=reduce_domains([7]*m,constraints)
    if d is None: return None,[],0
    out=[];examined=0
    def visit(dom):
        nonlocal examined
        if examined>=limit: raise OverflowError
        free=[x for x in range(m) if dom[x].bit_count()>1]
        if not free:
            examined+=1
            word=pack(geom,[v.bit_length() for v in dom])
            if all(generate(word,s,n)[0]==tuple(events) for s,(n,events) in observations.items()):
                out.append(word)
            return
        x=min(free,key=lambda x:dom[x].bit_count())
        for z in (1,2,4):
            if dom[x]&z:
                more=reduce_domains(dom[:x]+(z,)+dom[x+1:],constraints)
                if more:visit(more)
    try:visit(d)
    except OverflowError:return d,None,examined
    return d,out,examined

def boundary(geom,s,events):
    z=parse(geom)
    if s==-1: z=Q(z,-1)
    p=geom.count('1')+geom.count('3')
    n=len(z)
    pos={x:i for i,(_,x,y) in enumerate(z) if x!=None}
    pos.update({p+y:i for i,(_,x,y) in enumerate(z) if y!=None})
    def dist(a,b,strict=False):
        d=s*(pos[a]-pos[b])%n
        return n if strict and d==0 else d
    last={};prior={};active=set()
    for r,(t,i,j) in enumerate(events):
        a,b=last.get(i),last.get(j)
        if a is None and b is None:
            d=t-dist(i,j);out=None
        elif a is None:
            d=t-events[b][0]-dist(i,events[b][1],True);out=None
        elif b is None:
            d=t-events[a][0]-dist(events[a][2],j,True);out=None
        elif prior[a,events[a][2]] is None:
            assert prior[b,events[b][1]] is None
            x,y=events[b][1],events[a][2]
            delta=dist(y,x,True)
            d=t-events[a][0]-events[b][0]-delta
            out=(x,y) if delta==1 and z[pos[x]][0]==1 and z[pos[y]][0]==2 else None
        else:
            d=None
        if d is not None:
            before=t>0 and (t-1,i) not in active and (t-1,j) not in active
            yield r,d,before,out
        for x in (i,j):
            prior[r,x]=last.get(x);last[x]=r;active.add((t,x))

@lru_cache(maxsize=None)
def bound_mask(n,pattern,f,g,s,before,d,extras):
    mask=0
    for bit,vals in enumerate(product(range(3),repeat=n)):
        a,b,*other=(vals[x] for x in pattern)
        h=weights(s,before,0,f[a],g[b])[0]
        if extras and all(perm[v]==(1 if s==1 else 2) for perm,v in zip(extras,other)):
            h-=1
        if h==d:mask|=1<<bit
    return mask
