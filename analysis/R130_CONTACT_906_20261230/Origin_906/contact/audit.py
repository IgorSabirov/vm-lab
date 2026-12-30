"""Free LJ trajectory. Direct crossing of the force cutoff and tangent path."""
from pathlib import Path
import os,sys,csv,json
for key,val in dict(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',UCX_TLS='self',HWLOC_COMPONENTS='-linux,stop',HWLOC_SYNTHETIC='core:1 pu:1').items():
    os.environ.setdefault(key,val)
import numpy as np
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'traces/md'))
from sim import MD,init,N,L,wrap

RC=2.3
I,J=np.triu_indices(N,1)
E=np.eye(3)
seed=90801


def f(r):
    return 24*(2*r**(-13)-r**(-7))


def pair(dx):
    r=np.linalg.norm(dx)
    if r>=RC:return np.zeros(3),np.zeros((3,3))
    e=dx/r
    ee=np.outer(e,e)
    g=f(r)-f(RC)
    grad=24*(-26*r**(-14)+7*r**(-8))*ee+(g/r)*(E-ee)
    # dF_i/dx_j = - dF_i/d(x_i-x_j)
    return g*e,-grad


def finite(dx,H):
    eps=min(2.e-6,abs(np.linalg.norm(dx)-RC)/8)
    assert eps>1.e-11
    fd=np.stack([(pair(dx-eps*e)[0]-pair(dx+eps*e)[0])/(2*eps) for e in E],axis=1)
    return float(abs(fd-H).max())


def norm(a):
    return float(np.linalg.norm(a))


def motion(rate,s):
    h=1/rate
    x0,v0=init(seed,1,1)
    m=MD(h)
    m.reset(x0,s*v0)
    steps=rate//8
    x=[];r=[];com=energy=force_error=0.
    e0=m.l.get_thermo('etotal')
    for k in range(steps+1):
        if k:m.l.command('run 1 pre no post no')
        u=m.field('x')
        x.append(u)
        energy=max(energy,abs(m.l.get_thermo('etotal')/e0-1))
        com=max(com,norm(m.field('v').sum(axis=0)))
        d=wrap(u[I]-u[J])
        dist=np.sqrt(np.einsum('ij,ij->i',d,d))
        r.append(dist)
        # Reconstruct the total force by summing the analytic pair contributions.
        mask=dist<RC
        inside=dist[mask]
        F=d[mask]*((f(inside)-f(RC))/inside)[:,None]
        total=np.zeros_like(u)
        for a in range(3):
            total[:,a]=np.bincount(I[mask],F[:,a],minlength=N)-np.bincount(J[mask],F[:,a],minlength=N)
        force_error=max(force_error,float(abs(m.field('f')-total).max()))
    m.close()
    assert force_error<1e-9 and energy<1e-3 and com<1e-9
    r=np.array(r)
    dist_min=float(abs(r-RC).min())
    assert dist_min>1e-11
    on=r<RC
    initial=on[0]
    fresh=set()
    crossings=[];max_fd=0.
    for t,p in zip(*np.nonzero(~on[:-1] & on[1:])):
        k=int(t+1)
        i,j=int(I[p]),int(J[p])
        first=not initial[p] and p not in fresh
        if first:fresh.add(p)
        before=wrap(x[k-1][i]-x[k-1][j])
        after=wrap(x[k][i]-x[k][j])
        F0,H0=pair(before)
        F1,H1=pair(after)
        assert norm(H0)==norm(F0)==0 and norm(H1)>0 and norm(F1)>0
        assert np.array_equal(H1,pair(-after)[1].T)
        fd=max(finite(before,H0),finite(after,H1))
        max_fd=max(max_fd,fd)
        H2norm=path=scaled=None
        if k+2<=steps:
            H2=pair(wrap(x[k+1][i]-x[k+1][j]))[1]
            H2norm=norm(H2)
            scaled=norm(H2@H1)/2
            path=scaled*h**4
            assert (path>0)==bool(on[k+1,p])
        crossings.append([rate,s,k,s*k*h,i,j,int(first),r[0,p],r[k-1,p],r[k,p],norm(F0),norm(F1),
                          norm(H0),norm(H1),H2norm,path,scaled,fd])
    assert max_fd<1e-6
    firsts=[q for q in crossings if q[6]]
    paths=[q[15] for q in firsts if q[15] is not None]
    summary=dict(rate=rate,sign=s,steps=steps,pairs=len(I),initial_on=int(initial.sum()),
        initial_off=int((~initial).sum()),entries=len(crossings),exits=int(np.sum(on[:-1]&~on[1:])),
        firsts=len(firsts),first_k=firsts[0][2] if firsts else None,
        min_cut_margin=dist_min,min_H=min((q[13] for q in firsts),default=None),
        max_H=max((q[13] for q in firsts),default=None),max_fd_abs=max_fd,
        paths=len(paths),nonzero_paths=sum(t>0 for t in paths),
        min_path=min(paths,default=None),max_path=max(paths,default=None),
        max_force_abs=force_error,max_energy_rel=float(energy),max_momentum=com)
    print(summary,flush=True)
    return summary,crossings


def main():
    frames=[];entries=[];mesh=[]
    for s in (1,-1):
        byrate=[]
        for rate in (1024,2048):
            summary,rows=motion(rate,s)
            frames.append(summary);entries.extend(rows)
            byrate.append({(q[4],q[5]):q[2] for q in rows if q[6]})
        a,b=byrate
        mesh.append(dict(sign=s,both=len(set(a)&set(b)),coarse_only=len(set(a)-set(b)),fine_only=len(set(b)-set(a)),
                         max_age_difference=max((abs(a[k]/1024-b[k]/2048) for k in set(a)&set(b)),default=None)))
    with (ROOT/'entries.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('rate sign k t i j first_from_outside r0 r_before r_after F_before F_after H_before H_after H_next path_norm path_norm_over_h4 FD_max_abs'.split())
        w.writerows(entries)
    (ROOT/'summary.json').write_text(json.dumps(dict(seed=seed,runs=frames,mesh=mesh),indent=2)+'\n')


if __name__=='__main__':main()
