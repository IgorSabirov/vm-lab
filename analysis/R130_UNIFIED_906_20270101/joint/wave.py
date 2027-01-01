"""Physical ring state. Coincident mechanical sectors and coherent overlaps as in 906.1."""
import cmath
from functools import lru_cache
import math
import numpy as np
from .. import kernel, crystal


def _swap(key):
    n,b,w,i,f=key
    for j,m in enumerate(b):
        if m & 64:
            a=m&5
            if a in (1,4):
                return n,b[:j]+bytes([m^5])+b[j+1:],w,i,f
            break
    return key


def _over(a,b):
    if a==b:return 1.
    return cmath.exp(-abs(a-b)**2*.5 + 1j*(a.conjugate()*b).imag)


def _product(a,b):
    return (a.conjugate()*b).real if np.isscalar(a) else np.vdot(a,b).real


def _weights(z):
    """Trace out the oscillator only within equal discrete and mechanical sectors."""
    groups={}
    for (n,b,w,i,f),a in z.items():
        groups.setdefault((n,b,w,i),[]).append((f,a))
    for k,g in groups.items():
        total=0.
        for j,(f,a) in enumerate(g):
            total+=_product(a,a)
            for l in range(j):
                h,b=g[l]
                total+=2*_product(a,b*_over(f,h))
        yield k,total


def _project(z):
    # P = (1-X)/2 where X swaps the two one-bit colours of the marked A.
    out={}
    for key,a in z.items():
        alt=_swap(key)
        if key!=alt:
            h=.5*a
            out[key]=out.get(key,0j)+h
            out[alt]=out.get(alt,0j)-h
    return out


class Body:
    """Shared evaluation of the same physical move. Never stores comparison data."""
    def __init__(self,seed=202612303,rate=1024):
        self.rate=rate
        self.start=crystal.sim.init(seed,1,True)
        self.states=[self.start]
        self.cache={}

    def move(self,i,s,write):
        k=(i,s,bool(write))
        if k not in self.cache:
            x,v=self.states[i]
            if s==1:x,v,_=crystal.move(x,v,1,self.rate)
            v,d=crystal.reflect(x,v,write)
            read=-d if s==1 and write else d
            if s==-1:x,v,_=crystal.move(x,v,-1,self.rate)
            j=len(self.states)
            self.states.append((x,v))
            self.cache[k]=(j,read)
        return self.cache[k]


@lru_cache(maxsize=3)
def body(seed,rate):
    return Body(seed,rate)


class Wave:
    def __init__(self,upper,lower,mask=511,cut=0,width=4,probe=None,
                 seed=202612303,rate=1024,motion=True,swap=True,echo=False,vector=None):
        self.engine=kernel.Engine(upper,motion=motion,swap=swap)
        self.kind,self.wr=kernel.choice(mask)
        self.mask=mask
        self.initial=self.engine.init(cut,kernel.prepare(lower,mask),width,probe)
        self.z={(*self.initial,0,0j):1+0j if vector is None else vector.copy()}
        self.mech=body(seed,rate)
        self.echo=echo
        self.dead=0.
        self.min_read=math.inf

    def close(self):
        self.engine.names_move.cache_clear()

    def _wire(self,b,i,s):
        if not self.wr and not self.echo:return b,i
        j,on=crystal.active(b)
        i,d=self.mech.move(i,s,bool(self.wr&1) and on)
        if on and self.wr&2:
            self.min_read=min(self.min_read,abs(d))
            if d<0:b=crystal.exchange(b,j)
        return b,i

    def tick(self,s):
        out={}
        osc=cmath.exp(-1j*s)
        geom=bool(self.mask&256)
        collide=bool(self.mask&16)
        # During physical echoes identify equivalent coordinates in the same time slice.
        sectors={};fs=[]
        def canonical_body(i):
            if i not in sectors:
                x,v=self.mech.states[i]
                match=i
                for other in set(sectors.values()):
                    y,u=self.mech.states[other]
                    if np.max(abs(x-y))<1e-9 and np.max(abs(v-u))<1e-9:
                        match=other
                        break
                sectors[i]=match
            return sectors[i]
        for (n,b,w,i,f),a in self.z.items():
            n0=len(n)
            if s>0:
                (n,b,w),_=self.engine.structure(n,b,w,1,collide,geom)
            else:
                b,i=self._wire(b,i,-1)
            for y,c in self.engine.mix(b,self.kind,s):
                if s>0:
                    y,j=self._wire(y,i,s)
                    u=kernel.canonical(n,y,w)
                else:
                    j=i
                    u=kernel.canonical(*self.engine.structure(n,y,w,-1,collide,geom)[0])
                force=s*(len(u[0])-n0)*.5 if self.mask&128 else 0.
                base=osc*f
                kick=force*(osc-1)
                phase=(s-math.sin(s))*force**2+(kick*base.conjugate()).imag
                g=base+kick
                if self.echo:
                    j=canonical_body(j)
                    same=next((v for v in fs if abs(v-g)<1e-11),None)
                    if same is None:fs.append(g)
                    else:g=same
                key=(*u,j,g)
                out[key]=out.get(key,0j)+a*c*cmath.exp(1j*phase)
        self.z={}
        for k,a in out.items():
            r=abs(a) if np.isscalar(a) else np.linalg.norm(a)
            if self.echo and r<2e-13:self.dead+=r
            elif r:self.z[k]=a

    def port(self):
        return sum((p for _,p in _weights(_project(self.z))),0.)

    def phase(self,angle):
        # Works also for a diagonal angle on Q7 in the tensor control.
        if np.isscalar(angle) and not angle:return
        h=np.expm1(-1j*angle)
        for key,a in _project(self.z).items():
            v=self.z.get(key,0j)+h*a
            if np.isscalar(v) and v==0:self.z.pop(key,None)
            else:self.z[key]=v

    def reduced(self):
        """Factor the Gram form for Q7 observables of a joint wave."""
        groups={}
        for (n,b,w,i,f),a in self.z.items():
            groups.setdefault((n,b,w,i),[]).append((f,a))
        rows=[]
        for group in groups.values():
            if len(group)==1:
                rows.append(group[0][1])
            else:
                f,x=zip(*group)
                G=np.array([[_over(i,j) for j in f] for i in f])
                d,u=np.linalg.eigh(G)
                if d.min() < -1e-9:raise ArithmeticError("indefinite Gram matrix")
                rows.extend(np.sqrt(d.clip(0))[:,None]*(u.conj().T@x))
        return np.array(rows)

    def map_vectors(self,fn):
        keys=list(self.z)
        vals=fn(np.asarray(list(self.z.values())))
        self.z=dict(zip(keys,vals,strict=True))

    def observe(self):
        norm=length=c1=c2=c3=rad=0.
        for (n,b,w,i),p in _weights(self.z):
            norm+=p; length+=p*len(n)
            c=next((m&5 for m in b if m&64),0)
            if c==1:c1+=p
            elif c==4:c2+=p
            elif c==5:c3+=p
            rad+=p*kernel.inv(w)[2]
        if abs(norm-1)>1.e-8:raise ArithmeticError(('ring norm',norm))
        return dict(length=length,port=self.port(),c1=c1,c2=c2,c3=c3,rad=rad,
                    ring_norm=norm,paths=len(self.z))
