"""One step on three live states. Coupling constants are hypotheses, never scores."""
from functools import lru_cache
import math
import numpy as np
from .q7 import Q7
from .wave import Wave
from . import druse
from .growth import Growth

ARCS=('RQ','QR','RD','DR','QD','DQ')
PAIR=(3,12,48)


@lru_cache(maxsize=5)
def seven(radius):
    return Q7(radius)


class Joint:
    def __init__(self,upper='221',lower='328',word='246',growth='closed',
                 links=63,radius=2,k=.5,site=0,channels=7,packets=8,
                 gas=64,bath=0,h=.002,feed=14,repeat=0,spacing=3,
                 tensor=False,echo=False,preformed=False,order='signed',**ring):
        if growth not in ('closed','open'):raise ValueError('growth')
        if not (0<=links<=63 and 0<=channels<=7 and 0<=site<7 and packets>=1):
            raise ValueError('links, channels, site, packets')
        if tensor and links&3 not in (0,3):raise ValueError('tensor interaction needs both RQ and QR or neither')
        if growth=='open' and (preformed or echo):raise ValueError('open feed is not invertible')
        if growth=='closed' and channels!=7:raise ValueError('frequency selector only for open deposition')
        if not math.isfinite(k):raise ValueError('nonfinite interaction')
        self.Q=seven(radius)
        self.word=word
        self.tensor=tensor
        self.psi=self.Q.initial(word)
        self.R=Wave(upper,lower,echo=echo,vector=self.psi if tensor else None,**ring)
        self.site=site
        self.links=links
        self.enabled=tuple(bool(links&(1<<i)) for i in range(6))
        self.k=k
        self.h=h
        self.packets=packets
        self.keep=np.repeat([(channels>>i)&1 for i in range(3)],2)
        self.order=order
        if order not in ('signed','same'):raise ValueError('order')
        self.open=growth=='open'
        self.last={}
        if self.open:
            self.D=Growth(feed,repeat,spacing)
        else:
            if preformed:
                from .grown import grown
                self.D=grown()
            else:self.D=druse.initial(bath,gas)
            self.pair=druse.pair(self.D)

    def close(self):
        self.R.close()
        if self.open:self.D.close()

    def _qstate(self):
        return self.R.reduced() if self.tensor else self.psi

    def _qmove(self,dt,load=None):
        if self.tensor:self.R.map_vectors(lambda a:self.Q.evolve(a,dt,load))
        else:self.psi=self.Q.evolve(self.psi,dt,load)

    def _kick(self,s,p,n,to_r,to_q):
        rq,qr,_,_,_,_=self.enabled
        if self.tensor:
            angle=s*self.k*(to_r+(self.Q.n[self.site] if qr else 0.))
            self.R.phase(angle)
            if to_q:self.R.map_vectors(lambda a:self.Q.phase(a,self.site,s*self.k*to_q))
        else:
            self.R.phase(s*self.k*(to_r+qr*n))
            self.psi=self.Q.phase(self.psi,self.site,s*self.k*(to_q+rq*p))

    def _pulse(self,s):
        # Coupled Hamiltonian kick. Its generators commute with the three driving
        # coordinates, so the negative kick uses the instantaneous state alone.
        rq,qr,rd,dr,qd,dq=self.enabled
        p=self.R.port()
        n=self.Q.occupation(self._qstate(),self.site)
        x,v=self.D
        i,j=self.pair
        delta=x[i]-x[j]
        r=np.linalg.norm(delta)
        g=math.exp(-.5*(r-1.12)**2)
        self._kick(s,p,n,dr*g,dq*g)
        u=s*self.k*(rd*p+qd*n)*(r-1.12)*g*delta/r
        v[i]+=u
        v[j]-=u

    def _free(self,s):
        self.R.tick(s)
        self._qmove(s*self.packets/80)
        self.D=druse.advance(self.D,s,self.h)

    def _growth(self,s):
        # Growth is an open process for BOTH Hamiltonian orientations.
        rq,qr,rd,dr,qd,dq=self.enabled
        p=self.R.port()
        anchor=self.Q.C[self.site]
        signal=self.k*rd*p*anchor
        returned=0.
        self.pulse_log=[]
        for _ in range(self.packets):
            coord=self.Q.q(self._qstate())
            load,meta=self.D.step(qd*self.keep*coord+signal)
            self._qmove(s/80,dq*self.keep*load)
            returned+=float(load@anchor)
            self.pulse_log.append((meta,coord,load))
        self.last=meta
        n=self.Q.occupation(self._qstate(),self.site)
        self._kick(s,p,n,dr*returned/self.packets,0.)

    def tick(self,s):
        if s not in (-1,1):raise ValueError('sign')
        if self.open:
            if s==1 or self.order=='same':self.R.tick(s)
            self._growth(s)
            if s==-1 and self.order=='signed':self.R.tick(-1)
        elif s==1:
            self._free(1)
            self._pulse(1)
        else:
            self._pulse(-1)
            self._free(-1)

    def observe(self,detail=True):
        row=self.R.observe()
        obs=self.Q.observe(self._qstate())
        if abs(obs['norm']-1)>1.e-8:raise ArithmeticError('Q7 norm')
        row.update(q_norm=obs['norm'],q_edge=obs['edge'],q_el=obs['elastic'],
                   q_n=obs['occupation'][self.site],q_initial=obs['probabilities'][self.Q.words.index(self.word)])
        if detail:
            row.update({'q'+k:u for k,u in zip(self.Q.words,obs['probabilities'])})
            row.update({'mode'+str(i):u for i,u in enumerate(obs['q'])})
        if self.open:
            row.update({('packet' if k=='step' else k):v for k,v in self.last.items() if isinstance(v,int)})
            if detail:
                row['shape']=self.D.digest()
                for key in ('mass7','height7'):
                    row.update({key+'_'+str(i):v for i,v in enumerate(self.last[key])})
        else:
            x,v=self.D;i,j=self.pair
            r=x[i]-x[j]
            row.update(distance=np.linalg.norm(r),radial=r@(v[i]-v[j])/np.linalg.norm(r))
            row.update(druse.observe(self.D))
        return row


def trajectory(sign=1,steps=9,detail=True,**params):
    if steps<1:raise ValueError('positive number of steps required')
    model=Joint(**params)
    try:
        for i in range(steps):
            model.tick(sign)
            yield dict(sign=sign,step=i+1,**model.observe(detail))
    finally:model.close()
