"""LAMMPS serial runs, all samples linked by ID. Energy, momentum and force-shifted LJ in reduced LJ units."""
import os
os.environ.setdefault("UCX_TLS","self")
os.environ.setdefault("OMP_NUM_THREADS","1")
from pathlib import Path
import sys, csv, numpy as np, ctypes as ct, itertools as it
from scipy.spatial import cKDTree
from scipy.special import betaincc
from lammps import lammps
here=Path(__file__).resolve().parent
a=4**(1/3); L=4*a; N=256; U=1.5*(N-1)*.06
basis=np.array([[0,0,0],[0,.5,.5],[.5,0,.5],[.5,.5,0]])
sites=a*((np.array(list(it.product(range(4),repeat=3)))[:,None,:]+basis).reshape(-1,3)+.1)
tree=cKDTree(sites,boxsize=L)
origin=4*(2*16+2*4+2);other=origin+3
core=np.linalg.norm(sites-sites[origin],axis=1)<.8*a
assert core.sum()==13 and core[other]
def init(seed,defect,hot):
    x=sites.copy()
    if defect:
        x[origin]=sites[origin]-[.27*a,0,0]
        x[other]=sites[origin]+[.27*a,0,0]
    v=np.random.default_rng(seed).standard_normal((N,3));v-=v.mean(axis=0)
    v*=np.sqrt(2*U/np.sum(v*v))
    if hot:
        c=np.zeros_like(v);c[core]=v[core]-v[core].mean(axis=0)
        v=(v-c)*np.sqrt(2*U*.495/np.sum((v-c)**2))+c*np.sqrt(2*U*.505/np.sum(c*c))
    assert np.linalg.norm(v.sum(0))<1e-11 and abs(np.sum(v**2)-2*U)<1e-11
    return x,v
def wrap(x):return x-L*np.rint(x/L)
def ws(x):return np.bincount(tree.query(x%L)[1],minlength=N)
def share(v):
    q=v[core]-v[core].mean(axis=0)
    return np.sum(q*q)/np.sum(v*v)
def logprob(f,w=.01):
    j=int(np.floor(f/w+1.e-12))
    p=betaincc(18,364.5,j*w)-betaincc(18,364.5,(j+1)*w)
    if p>1e-250:return np.log(p)
    # Exact finite sum for the survival probability I_(1-x)(364.5,18).
    def tail(x):
        if x>=1:return -np.inf
        r=s=1.
        for k in range(1,18):
            r*=(363.5+k)*x/k
            s+=r
        return 364.5*np.log1p(-x)+np.log(s)
    h=tail(j*w)
    return h+np.log1p(-np.exp(tail((j+1)*w)-h))
def shuffle(v,seed):
    res=v.copy();g=np.random.default_rng(20261230+seed)
    for m in (core,~core):res[m]=g.permutation(res[m])
    assert abs(share(v)-share(res))<1e-13 and np.linalg.norm(res.sum(0)-v.sum(0))<1e-10
    return res
class MD:
    def __init__(self,dt):
        self.l=lammps(cmdargs=['-log','none','-screen','none','-nocite'])
        self.dt=dt
        self.l.commands_string((here/'lj.in').read_text().format(L=L,dt=dt))
    def reset(self,x,v):
        b=self.l
        if b.get_natoms():
            for s,w in [('x',x),('v',v)]:
                u=np.ascontiguousarray(w,dtype='d')
                b.scatter_atoms(s,1,3,u.ctypes.data_as(ct.POINTER(ct.c_double)))
        else:
            b.create_atoms(N,list(range(1,N+1)),[1]*N,list(x.flatten()),list(v.flatten()))
        b.command('run 0 post no')
        assert np.allclose(self.field('x'),x,atol=1e-14,rtol=0) and np.array_equal(self.field('v'),v)
    def run(self,t):
        n=round(t/self.dt)
        assert abs(self.dt*n-t)<1e-11
        self.l.command(f'run {n} post no')
    def field(self,s):
        return np.ctypeslib.as_array(self.l.gather_atoms(s,1,3)).copy().reshape(N,3)
    def snapshot(self):
        b=self.l
        ids=b.numpy.extract_atom('id')[:N].copy()
        cent=b.numpy.extract_compute('centro',1,1)[:N].copy()[np.argsort(ids)]
        x,v=self.field('x'),self.field('v')
        E=b.get_thermo('etotal')
        return x,v,cent,E
    def close(self):self.l.close()
def runone(seed,defect,hot,dt,tau,sign,keep=False):
    x0,v0=init(seed,defect,hot);v0*=sign
    md=MD(dt);md.reset(x0,v0);w0=ws(x0)
    assert int((w0==0).sum())==defect
    init_state=md.snapshot()
    x0,v0,c0,e0=init_state
    assert abs(e0)>1
    lst=[];states={}
    def take(mode,t):
        x,v,c,e=md.snapshot();w=ws(x);f=share(v);j=int(f*100)
        dx=wrap(x-x0)
        row=[seed,int(defect),int(hot),dt,tau,sign,mode,t,int((w==0).sum()),int((w!=w0).sum()),np.linalg.norm(c-c0)/np.linalg.norm(c0) if defect else np.nan, c.sum(),
             np.sqrt(np.mean(np.sum(dx*dx,axis=1))), np.sqrt(np.mean(np.sum((v+v0)**2,axis=1))), e,(e-e0)/abs(e0),
             np.linalg.norm(v.sum(0)),np.sum(v*v)/2,f,logprob(f),logprob(f,.02),logprob(f,.005)]
        assert abs(e-md.l.get_thermo('pe')-np.sum(v*v)/2)<1e-8
        lst.append(row)
        if keep:states[mode+str(t)]=np.c_[x,v,c,w]
        return x,v
    take('start',0)
    duration=tau/10
    for k in range(1,11):
        md.run(duration)
        x,v=take('out',k*duration)
    for mode,vel in [('reverse',-v),('shuffle',shuffle(-v,seed)),('continue',v)]:
        md.reset(x,vel)
        for k in range(1,11):
            md.run(duration);take(mode,tau+k*duration)
    md.close()
    return lst,states
header='seed defect hot dt tau sign branch time vacancies changed_ws rel_csp csp_sum rms_x rms_v_plus_v0 energy rel_energy_error momentum K fraction logP logP_02 logP_005'.split()
def run(out,which):
    out=Path(out);out.mkdir(exist_ok=True,parents=True)
    if which=='test':cases=[(90600,1,1,.001,.5,1)]
    if which=='main':cases=it.product(range(90600,90608),[1],[1],[.001],[.5,2.],[1,-1])
    if which=='mesh':cases=it.product(range(90600,90604),[1],[1],[.002,.0005],[.5,2.],[1,-1])
    if which=='control':cases=((s,d,h,.001,t,b)for s,(d,h),t,b in it.product(range(90600,90608),[(1,0),(0,1),(0,0)],[.5,2.],[1,-1]))
    if which=='late':cases=it.product(range(90600,90604),[1],[1],[.001],[4.,8.],[1,-1])
    with open(out/(which+'.csv'),'w')as f:
        w=csv.writer(f);w.writerow(header)
        for p in cases:
            keep=(p[0]==90600 and p[-1]==1 and which=='main')
            rows,states=runone(*p,keep=keep);w.writerows(rows);f.flush()
            if keep:np.savez_compressed(out/('snapshots_'+str(p[4])+'.npz'),sites=sites,core=core,**states)
            print(p,[(r[6],r[8],r[9],round(r[10],6),f'{r[12]:.3g}',round(r[-3],3)) for r in rows[::10]],'drift',max(abs(r[15])for r in rows),flush=True)
if __name__=='__main__':run(*sys.argv[1:])
