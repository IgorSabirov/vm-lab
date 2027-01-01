"""One reversible structural kernel. The two time rays start at the same state.

m and r select initial bits only. The dynamics never inspect a comparison run.
F off and F on use the same path expansion with different final Gram sums.
"""
import cmath, math, itertools
from functools import lru_cache
from . import lower as rings, ports

BITS = "VQmrDWRFI"
FULL = (1 << len(BITS)) - 1
WORDS = {"A": "111111221212222222112121", "B": "111112111121222221222212"}
OBS = "nodes norm trigger splits M J c13 c31 length rad writes U Bc Bw Vhidden".split()

def choice(mask):
    if not isinstance(mask, int) or not 0 <= mask <= FULL:
        raise ValueError(f"expected a mask in 0..{FULL}")
    return ("S", "G", "solo", "minus")[mask & 3], (mask >> 5) & 3

def prepare(lower, mask):
    choice(mask)
    bits = (3 if mask & 4 else 0) | (12 if mask & 8 else 0)
    return rings.out(x & bits for x in rings.read(lower))

def canonical(n,b,w):
    j=n.index(min(n))
    if not j:return n,b,w
    return n[j:]+n[:j],b[j:]+b[:j],w[j:]+w[:j]
AA=5|16|64
BB=10|32
class Engine(ports.Ring):
    def __init__(self,word,*,motion=True,swap=True):
        self.motion,self.swap=motion,swap
        if not word: raise ValueError("empty ring")
        super().__init__(word)
        self.names_move=lru_cache(16384)(self.names_move)
    def names_move(self,n):
        return tuple(self.join(self.half(a,1),self.half(b,0)) for a,b in zip(n,n[1:]+n[:1]))

    def init(self, cut=None, lower="", width=4, probe=None):
        size = len(self.start)
        if len(lower)>size or width<0:
            raise ValueError("lower too long or negative width")
        b = bytearray(v for _,v in self.start)
        if cut is not None:
            for i,v in enumerate(b):
                if (i-cut)%size < width:
                    b[i] |= (16 if v&5 else 0) | (32 if v&10 else 0)
            if probe is None:
                probe = next((i for i,v in enumerate(b) if v&5), None)
        if probe is not None:
            if not (0<=probe<size and b[probe]&5):
                raise ValueError("probe must name an occupied A port")
            b[probe] |= 64
        return tuple(range(size)), bytes(b), bytes(rings.read(lower.ljust(size,'0')))

    def classical(self, state, sign=1, kind="G", collision=True, geometry=True):
        """One deterministic step without a cut rotation. kind 'C1' bypasses colour."""
        if sign not in (1,-1) or kind not in ("G","S","C1"):
            raise ValueError("sign must be +1 or -1 and kind G, S or C1")
        n,b,w = state
        if sign>0:
            (n,b,w), event = self.structure(n,b,w,sign,collision,geometry)
        if kind!="C1":
            b = next(self.mix(b,kind,sign))[0]
        if sign<0:
            (n,b,w), event = self.structure(n,b,w,sign,collision,geometry)
        return (n,b,w), event

    def mix(self,b,kind,s):
        # Every colour gate U is factored as (U S^{-1}) S.
        # Disabling the rightmost involution leaves U S on + and S U* on -.
        if self.swap:
            return colour(b,kind,s)
        if s>0:
            return colour(swap_layers(b),kind,s)
        return ((swap_layers(y),c) for y,c in colour(b,kind,s))

    def structure(self,n,b,w,s,collision=True,geometry=True):
        if s>0:
            if collision: w = collide(w,1)
        else:
            n,b,w = self.transport(n,b,w,-1)
        if geometry:
            (n,b,w), event = self.rewrite(n,b,w,s)
        else:
            event = (0,)*10
        if s>0:
            n,b,w = self.transport(n,b,w,1)
        elif collision:
            w = collide(w,-1)
        return (n,b,w),event

    def transport(self,n,b,w,s):
        if not self.motion: return n,b,w
        a,c=(BB,AA) if s>0 else (AA,BB)
        return self.names_move(n),bytes((x&a)|(y&c) for x,y in zip(b,b[1:]+b[:1])),bytes((x&a)|(y&c) for x,y in zip(w,w[1:]+w[:1]))
    def _rewrite(self,n,b,w,s):
        # simultaneous vacuum-supported involution, counts at its input
        p=[-1 if k else m&15 for m,k in zip(b,w)]
        nn=[];bb=bytearray();ww=bytearray()
        split=merge=hit=cross=col13=col31=0
        delay,hidden=(12,(8,4)) if s>0 else (3,(1,2))
        for i,(u,x,y) in enumerate(zip(n,b,w)):
            j=(i+1)%len(b);z=p[i];pair=z,p[j]
            if x&5 and x&10 and z!=delay:
                cross+=1
                col13+=int(x&15==11);col31+=int(x&15==7)
            if z in (3,12):
                split+=1;hit+=bool(x&48)
                nn.extend((self.half(u,0),self.half(u,1)))
                bb.extend((x&AA,x&BB) if z==3 else (x&BB,x&AA))
                ww.extend((0,0))
            elif pair in ((1,2),(8,4)):
                merge+=1;cross+=int(pair==hidden);hit+=bool((x|b[j])&48)
                nn.append(self.join(u,n[j]));bb.append(x|b[j]);ww.append(0)
            elif (p[i-1],z) not in ((1,2),(8,4)):
                nn.append(u);bb.append(x);ww.append(y)
        assert len(nn)-len(n)==split-merge
        return (tuple(nn),bytes(bb),bytes(ww)),(int(hit>0),split,merge,cross,col13,col31)

    def rewrite(self,n,b,w,s):
        image,event=self._rewrite(n,b,w,s)
        u,vis=(12,(8,4)) if s>0 else (3,(1,2))
        U=Bc=Bw=V=0
        for i,x in enumerate(b):
            j=(i+1)%len(b);m=x&15
            if m&5 and m&10:
                if m not in (3,12):Bc+=1
                elif w[i]:Bw+=1
                elif m==u:U+=1
            if not w[i] and not w[j] and (m,b[j]&15)==vis:V+=1
        _,S,M,J=event[:4]
        assert S-M==J+U-Bc-Bw-M-V
        return image,(*event,U,Bc,Bw,V)

def swap_layers(b):
    return bytes((x&112)|ports.S(x&15) for x in b)

def crossings(upper,sign,step):
    """I disabled. Count actual port crossings at transport on the fixed ring."""
    w=rings.read(upper)
    shift=step-1 if sign>0 else -step
    return sum(bool(b&10) and bool(w[(i+shift)%len(w)]&5) for i,b in enumerate(w))

@lru_cache(32768)
def collide(w,s):
    return bytes(rings.D(w,s))

@lru_cache(None)
def velocity(s,path,seed):
    from . import crystal
    coarse = crystal.evolve(s,1024,path,seed)[3]
    fine = crystal.evolve(s,2048,path,seed)[3]
    if coarse*fine<=0:
        raise ArithmeticError(("unresolved read sign",s,path,coarse,fine))
    return coarse

def wire(b,s,path,wr,seed):
    from . import crystal
    pos,active = crystal.active(b)
    path += (int(bool(wr&1) and active),)
    if wr&2 and active:
        d = velocity(s,path,seed)
        if s>0 and path[-1]: d=-d
        if d<0: b=crystal.exchange(b,pos)
    return b,path

@lru_cache(None)
def rule(x,kind,s):
    return tuple((y|(x&64),complex(*a)/ports.scale(x&63,kind,s))
                 for y,a in ports.rule(x&63,kind,s))
def colour(b,kind,s):
    q=bytearray(len(b));ids=[];options=[]
    for j,m in enumerate(b):
        r=rule(m,kind,s)
        if len(r)==1:
            q[j],a=r[0];assert a==1
        else:ids.append(j);options.append(r)
    for v in itertools.product(*options):
        a=1
        for j,(m,z) in zip(ids,v):q[j]=m;a*=z
        yield bytes(q),a

@lru_cache(65536)
def osc(s,ds):
    if not ds:return 0j,0.
    q,h=osc(s,ds[:-1]);r=cmath.exp(-1j*s);f=ds[-1]*.5
    beta=(r-1)*f
    return r*q+beta,h+(s-math.sin(s))*f*f+(beta*(r*q).conjugate()).imag
@lru_cache(65536)
def overlap(s,d,e):
    a,x=osc(s,d);b,y=osc(s,e)
    return cmath.exp(-abs(a-b)**2/2+1j*(y-x+(a.conjugate()*b).imag))
def probability(s,branches):
    r=abs(sum(branches.values()))**2
    if len(branches)==1:return r,r
    p=sum(abs(z)**2 for z in branches.values())
    for (d,a),(e,b) in itertools.combinations(branches.items(),2):
        p+=2*(a.conjugate()*b*overlap(s,d,e)).real
    assert p>=-1e-12
    return r,p
@lru_cache(65536)
def inv(w):
    m,c,r=rings.charge(w)
    return m,c-r,r
def paths(H,start,s,mask=FULL,N=9,seed=202612303,omit=None,observer=None):
    """Emit j, field, *OBS. An observer receives the end-of-tick amplitudes.
    omit is an optional schedule of external ablations, e.g. {6:"R"}.
    """
    if not __debug__: raise RuntimeError("checks require python without -O")
    if s not in (1,-1) or N<1: raise ValueError("invalid ray or horizon")
    kind,wr=choice(mask)
    if omit and any(t<1 or t>N or set(v)-set("DWRI") for t,v in omit.items()):
        raise ValueError("only one-based D,W,R,I omissions are supported")
    if omit and any("D" in v for v in omit.values()):
        changing_D=True
    else:
        changing_D=False
    # a path of active W values is used solely to share an LJ calculation
    states={(*start,()):{():1+0j}}
    m,h,r0=inv(start[2])
    last=[len(start[0])]*2
    for k in range(1,N+1):
        off = (omit or {}).get(k,"")
        collision = bool(mask&16) and "D" not in off
        geometry = bool(mask&256) and "I" not in off
        active_wr = wr & ((0 if "W" in off else 1) | (0 if "R" in off else 2))
        nxt={};evs={}
        vals=[[0.]*14 for _ in range(2)]
        def accumulate(event,branches,u,r,hist):
            for v,p in zip(vals,probability(s,branches)):
                v[0]+=p
                for l,quantity in enumerate(event[:6],1):v[l]+=p*quantity
                for l,quantity in enumerate(event[6:],10):v[l]+=p*quantity
                v[7]+=p*u;v[8]+=p*r;v[9]+=p*sum(hist)
        for (n,b,w,hist),amps in states.items():
            if s>0:
                (n1,b1,w1),event=H.structure(n,b,w,s,collision,geometry)
                accumulate(event,amps,len(b1),inv(w1)[2],hist)
            else:
                if wr:b,hist=wire(b,s,hist,active_wr,seed)
                n1,b1,w1=n,b,w
            for y,c in H.mix(b1,kind,s):
                mh=hist
                if s>0:
                    if wr:y,mh=wire(y,s,hist,active_wr,seed)
                    key=(*canonical(n1,y,w1),mh)
                else:
                    z,event=H.structure(n1,y,w1,s,collision,geometry)
                    key=(*canonical(*z),mh)
                    assert evs.setdefault(key,event)==event
                d=s*(event[1]-event[2])
                m1,h1,r1=inv(key[2])
                assert m1==m
                if not changing_D and not collision: assert r1==r0
                if not changing_D and collision and H.motion: assert h1==h
                target=nxt.setdefault(key,{})
                for ds,a in amps.items():
                    t=ds+(d,)
                    target[t]=target.get(t,0j)+a*c
        states={key:{d:a for d,a in aa.items() if a} for key,aa in nxt.items() if any(aa.values())}
        if s<0:
            for key,aa in states.items():
                accumulate(evs[key],aa,len(key[0]),inv(key[2])[2],key[3])
        else:
            assert abs(sum(abs(sum(a.values()))**2 for a in states.values())-1)<1e-10
            if k==N:
                assert abs(sum(probability(s,a)[1] for a in states.values())-1)<1e-10
        if observer: observer(k,states)
        for mode,v in enumerate(vals):
            assert abs(v[0]-1)<1e-10 and abs(v[7]-last[mode]-v[2]+v[3])<1e-10
            last[mode]=v[7]
            yield (k-1,mode,len(states),*v)

def run(upper, lower="", sign=1, steps=9, mask=FULL, cut=0, width=4,
        probe=None, seed=202612303, omit=None, observer=None, motion=True, swap=True):
    """Public single-ray generator, with a fully enabled ring by default."""
    H=Engine(upper,motion=motion,swap=swap)
    start=H.init(cut,prepare(lower,mask),width,probe)
    for j,f,*row in paths(H,start,sign,mask,steps,seed,omit,observer):
        if f==int(bool(mask&128)):
            data=dict(zip(OBS,row,strict=True))
            data["E"]=data["J"] if mask&256 else crossings(upper,sign,j+1)
            if not motion:data["E"]=0
            # A single omitted I sees the actual arriving occupancy, not the
            # original fixed layout. Its crossings are not in the ledger.
            if motion and mask&256 and "I" in (omit or {}).get(j+1,""):data["E"]=None
            yield dict(step=j+1,sign=sign,mask=mask,motion=motion,swap=swap,**data)
