"""Tomography in Geo_906, with the original named dynamics in second.py and law.py.
Run from any directory with Python 3.10+, NumPy. No network, no measurement in flight.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
from pathlib import Path
import csv
import numpy as np
import law, second as q
OUT=Path(__file__).resolve().parent/'data'
OUT.mkdir(exist_ok=True)
def save(name,rows):
    with (OUT/(name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

TOL=1.e-10
def rank(A,eps=TOL):
    return int(np.sum(np.linalg.svd(np.array(A).reshape(-1,3),compute_uv=False)>eps))
def info(W):
    amp=np.asarray(list(W.values()))
    n=np.asarray([5-q.R(x) for x in W])
    l=np.asarray([len(x) for x in W])
    c=np.asarray([sum((m>>2).bit_count() for _,m in x) for x in W])
    assert min(n)>=0 and max(n)<=2 and np.all(n+c+l==5)
    return amp,n,l,c
def step(W,s,g):
    for op in ('NJIQPS' if s>0 else 'SPQIJN'):
        V={}
        for x,a in W.items():
            for y,b in q.terms(x,op,s,g):V[y]=V.get(y,0)+a*b
        W=V
    return W
def seed(t0,g):
    q.r=law.Ring('906')
    W={q.r.start:1.}
    for _ in range(abs(t0)):W=step(W,np.sign(t0),g)
    assert all(len(x)==3 and q.R(x)==5 for x in W)
    if t0==-3:part=lambda x:int(any(m==0 for _,m in x))
    elif t0==3:
        assert set(law.word(x) for x in W)=={'F12','348'}
        part=lambda x:int(law.word(x)=='348')
    p=np.bincount([part(x) for x in W],weights=[abs(a)**2 for a in W.values()])
    assert np.allclose(p,([.125,.875] if t0==-3 else [.5,.5]),atol=1.e-14,rtol=0)
    basis={x:np.eye(2,dtype=complex)[part(x)]*a/np.sqrt(p[part(x)]) for x,a in W.items()}
    return basis,np.sqrt(p)
def coeff(A):
    # Tr(A rho) = a0 + ax X + ay Y + az Z for rho=(1+X sigma_x+Y sigma_y+Z sigma_z)/2
    return np.array([np.trace(A).real/2,A[0,1].real,-A[0,1].imag,(A[0,0]-A[1,1]).real/2])
def cuts(v,s,T,g,t0,initial,tables):
    result=[]
    for k in range(T+1):
        if k:v=step(v,s,g)
        a,n,l,c=info(v)
        eff=lambda f:a.conj().T@(f[:,None]*a)
        norm_err=np.max(np.abs(a.conj().T@a-np.eye(2)))
        bal_err=np.max(np.abs(eff(n)+eff(l)+eff(c)-5*np.eye(2)))
        assert max(norm_err,bal_err)<1.e-11
        nc=coeff(eff(n))
        ops={'mean_N':nc,'mean_L':coeff(eff(l)),'mean_C':coeff(eff(c))}
        for key,vals,rng in [('n',n,range(3)),('l',l,range(2,5))]:
            for j in rng:ops[key+str(j)]=coeff(eff(vals==j))
        joint=[coeff(eff((n==j)&(l==i))) for j in range(3) for i in range(2,5)]
        ID=dict(t0=t0,g=g,s=s,depth=k,t=t0+s*k)
        if g==.5:
            for obs,b in ops.items():
                tables['observables'].append(dict(**ID,obs=obs,offset=b[0],X=b[1],Y=b[2],Z=b[3]))
        wp=abs(a)**2@(initial**2);w=abs(a@initial)**2
        if t0+s*k==0:assert abs(w[list(v).index(q.r.start)]-1)<1.e-12
        result.append(dict(**ID,states=len(a),mean_N=w@n,mean_L=w@l,mean_C=w@c,
            delta_N=(w@n-result[-1]['mean_N']) if k else 0.,
            pin_N=wp@n,p4=w@(l==4),pin_p4=wp@(l==4),norm_error=norm_err,energy_error=bal_err,
            b=nc,hist=np.array([ops[m][1:] for m in ('n1','n2','l2','l4')]),joint=np.array(joint)[:,1:]))
    return result

def analyze(trace,tables,origin):
    rows=[];pairs=[];knots=[];M=[];maxerr=0.
    for k,d in enumerate(trace):
        b,H,J=d['b'],d['hist'],d['joint']
        prior=rank(rows) if rows else 0
        rows.append(b[1:]);r=rank(rows)
        if prior<r:knots.append(k);M.append(b)
        pairs.append(H)
        row={key:x for key,x in d.items() if key not in ('b','hist','joint')}
        row.update(origin=origin,k=k,rank_mean=r,rank_N_single=rank(H[:2]),rank_L_single=rank(H[2:]),
                   rank_marginals_single=rank(H),rank_joint_single=rank(J),rank_both_history=rank(pairs),
                   min_sv_history=np.linalg.svd(rows,compute_uv=False)[-1] if k>=2 else 0.)
        if origin==0:row['delta_N']=(d['mean_N']-trace[k-1]['mean_N']) if k else 0.
        tables['ranks'].append(row)
    m=np.array(M);det=cond=error=''
    if len(knots)==3:
        B=m[:,1:];det=np.linalg.det(B);cond=np.linalg.cond(B)
        psi=np.array([trace[k]['mean_N'] for k in knots])
        recon=np.linalg.solve(B,psi-m[:,0])
        expected=np.array([np.sqrt(7)/4,0.,-.75]) if d['t0']==-3 else np.array([1.,0.,0.])
        error=np.max(np.abs(recon-expected))
        assert error<1.e-8
    first=lambda fun:next((k for k,x in enumerate(trace) if fun(x)==3),'')
    tables['summary'].append(dict(t0=d['t0'],g=d['g'],s=d['s'],origin=origin,
        first_full_mean=knots[-1] if len(knots)==3 else '',independent_depths=' '.join(map(str,knots)),
        det=det,cond=cond,actual_recon_error=error,
        first_full_marginals=first(lambda x:rank(x['hist'])),first_full_joint=first(lambda x:rank(x['joint'])),
        max_balance_error=max(x['energy_error'] for x in trace),max_norm_error=max(x['norm_error'] for x in trace)))
def main():
    tables={k:[] for k in ('summary','ranks','observables')}
    for g in (0.,.48,.5,.52):
        for t0 in (-3,3):
            v,p=seed(t0,g);combined={}
            for s in (-1,1):
                T=13 if g==.5 else 12
                t=cuts(v,s,T,g,t0,p,tables)
                analyze(t,tables,t0)
                combined.update({a['t']:a for a in t})
            if g==.5:
                # Same code transported to the original 906, no change of input coordinates.
                for s in (-1,1):
                    t=[dict(combined[s*k],s=s) for k in range(11)]
                    analyze(t,tables,0)
    for name,rows in tables.items():save(name,rows)
    for r in tables['summary']:
        if r['g']==.5 and r['origin']==r['t0']:
            assert r['first_full_mean']=={(-3,-1):7,(-3,1):11,(3,-1):9,(3,1):7}[r['t0'],r['s']]
    print('Tests passed. Ranks exclude the known trace.')
if __name__=='__main__':main()
