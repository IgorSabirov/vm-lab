"""Echoes, independent legacy projections and absence of observer feedback."""
import json
from pathlib import Path
import numpy as np
from .joint import Joint, trajectory
from .. import kernel


def echo(first,N=4,tensor=False,upper='221',lower='328',radius=2,links=63,h=.002):
    m=Joint(upper,lower,links=links,tensor=tensor,radius=radius,echo=True,h=h)
    try:
        x0,v0=(a.copy() for a in m.D)
        p0=v0.sum(axis=0)
        l0=np.cross(x0,v0).sum(axis=0)
        q0=m.psi.copy()
        peak=0;momentum=angular=norm=0.
        for s in [first]*N+[-first]*N:
            m.tick(s)
            peak=max(peak,len(m.R.z))
            x,v=m.D
            momentum=max(momentum,float(abs(v.sum(axis=0)-p0).max()))
            angular=max(angular,float(abs(np.cross(x,v).sum(axis=0)-l0).max()))
            norm=max(norm,abs(m.R.observe()['ring_norm']-1))
        x,v=m.D
        ans=dict(first=first,N=N,tensor=tensor,upper=upper,lower=lower,radius=radius,
                 links=links,h=h,peak=peak,terms=len(m.R.z),momentum=momentum,angular=angular,
                 norm=norm,druse_x=float(abs(x-x0).max()),druse_v=float(abs(v-v0).max()),
                 discarded=float(m.R.dead))
        total=noninitial=0.
        main=None
        for (n,b,w,i,f),a in m.R.z.items():
            size=float(np.linalg.norm(a))
            total+=size
            X,V=m.R.mech.states[i]
            X0,V0=m.R.mech.start
            errors=[float(abs(X-X0).max()),float(abs(V-V0).max()),abs(f)]
            if (n,b,w)!=m.R.initial or max(errors)>1.e-7:
                noninitial+=size
            else:
                if main is not None:raise ArithmeticError('duplicate initial sector')
                main=a
                ans.update(lattice_x=errors[0],lattice_v=errors[1],field=errors[2])
        if main is None:raise ArithmeticError('no return')
        ans.update(noninitial=noninitial,amplitude=float(np.linalg.norm(main-(q0 if tensor else 1))),
                   q_error=float(np.linalg.norm(m.psi-q0)) if not tensor else float(np.linalg.norm(main-q0)))
        ans['max_error']=max(ans[k] for k in ('momentum','angular','norm','druse_x','druse_v',
            'discarded','lattice_x','lattice_v','field','noninitial','amplitude','q_error'))
        return ans
    finally:
        m.close()


def standalone():
    tests=[]
    for upper,lower in [('221','328'),('906','20B'),('300','328')]:
        for s in (1,-1):
            a=list(kernel.run(upper,lower,s,9))
            b=list(trajectory(s,9,links=0,upper=upper,lower=lower))
            dev=max(abs(r[k]-v[k]) for r,v in zip(a,b,strict=True) for k in ('length','rad'))
            if dev>1.e-9:raise ArithmeticError('legacy projection')
            tests.append(dict(upper=upper,lower=lower,sign=s,max_error=dev))
    return tests


def blind(growth,sign):
    m=Joint(growth=growth,links=63,radius=1)
    n=Joint(growth=growth,links=63,radius=1)
    try:
        for i in range(5):
            m.tick(sign);n.tick(sign)
            m.observe(True)
        if not (m.R.z==n.R.z and np.array_equal(m.psi,n.psi)):
            raise ArithmeticError('observer changed the state')
        if m.open:
            assert m.D.digest()==n.D.digest()
        else:
            assert all(np.array_equal(a,b) for a,b in zip(m.D,n.D))
        return True
    finally:
        m.close();n.close()


def run(dest):
    dest=Path(dest);dest.mkdir(exist_ok=True,parents=True)
    data={'echoes':[], 'legacy': standalone()}
    for s in (1,-1):
        for opts in (dict(N=4),dict(N=4,tensor=True,radius=1),dict(N=6),dict(N=9),
                     dict(N=6,upper='906',lower='20B'),dict(N=6,h=.001)):
            result=echo(s,**opts)
            print('echo',result,flush=True)
            data['echoes'].append(result)
    data['observer']={g+str(s):blind(g,s) for g in ('open','closed') for s in (1,-1)}
    (dest/'validation.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    assert all(r['max_error']<1e-8 for r in data['echoes'])
    return data
