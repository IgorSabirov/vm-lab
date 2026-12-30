"""Additional loads on the same initial bodies. These copies have no descendants."""
from run import *
import itertools
def scale(x,v,axis,dose):
    if dose==0:return np.zeros_like(x)
    w=kick(x,axis,1.)
    a=.5*np.sum(w*w);b=np.sum(w*v)
    c=(np.sqrt(b*b+4*a*dose*len(x))-b)/(2*a)
    dv=w*c
    assert abs(.5*np.sum((v+dv)**2-v*v)/len(x)-dose)<1.e-11
    return dv
def probe(tag,mode):
    d=np.load(file(tag));x=d['x'];v=d['v'];s=dt
    u=np.array([-.2,1,0]);u/=np.linalg.norm(u)
    if mode=='same':dv=scale(x,v,axis,1.9)
    elif mode=='cross':dv=scale(x,v,u,.65)
    elif mode=='zero':dv=np.zeros_like(x)
    else:
        assert mode in ('half','quarter')
        s=.002 if mode=='half' else .001
        dv=d['dv']
    bx,bv,e=strike(x,v,dv,s)
    return dict(bx=bx,bv=bv,energy=e,dv=dv,dt=s)
def process(tag):
    path=ROOT/'probes'/tag
    path.mkdir(exist_ok=True,parents=True)
    for m in ['same','cross','zero']+(['half','quarter'] if tag[0]=='0' and not tag[2:].strip('0') else []):
        z=path/(m+'.npz')
        if not z.is_file():
            np.savez(path/'temp.npz',**probe(tag,m))
            (path/'temp.npz').replace(z)
            print(tag,m,flush=True)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='all':
            for q in sorted((ROOT/'data').glob('*/run.npz')):process(q.parent.name)
        elif arg.startswith('@'):
            # Deepest-first order follows the order of the growth jobs.
            while True:
                pending=[p.parent.name for p in (ROOT/'data').glob(arg[1:]+'*/run.npz') if not (ROOT/'probes'/p.parent.name/'done').is_file()]
                if not pending:
                    if (ROOT/'tree.done').exists():break
                    time.sleep(3)
                    continue
                for t in sorted(pending):
                    process(t)
                    (ROOT/'probes'/t/'done').touch()
        else:process(arg)
