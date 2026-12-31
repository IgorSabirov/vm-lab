"""Independent planar registry check using six near-antipodal neighbours.
This diagnostic does not use the flanks' fitted crystallographic orientations."""
from pathlib import Path
import numpy as np,csv,itertools
from functools import lru_cache
P=Path(__file__).resolve().parent
L=1.55/np.sqrt(2)
def polar(A):
    u,_,v=np.linalg.svd(A);u[:,-1]*=np.sign(np.linalg.det(u@v));return u@v
def frame(x,c):
    y=x-x[c];z=y[np.argsort(np.sum(y*y,axis=1))[1:13]]
    w=z/np.linalg.norm(z,axis=1)[:,None]
    err=np.linalg.norm(w[:,None,:]+w[None,:,:],axis=2).min(axis=1)
    sel=np.argsort(err);g=z[sel[:6]]
    n=np.linalg.svd(g,full_matrices=False)[2][-1]
    p=g[0]-n*(g[0]@n);p/=np.linalg.norm(p)
    q=np.cross(n,p)
    angles=np.arctan2(g@q,g@p)
    delta=np.angle(np.mean(np.exp(6j*angles)))/6
    u=np.cos(delta)*p+np.sin(delta)*q;v=np.cross(n,u)
    basis=L*np.array([u,.5*u+np.sqrt(.75)*v])
    residual=np.arccos(np.clip(np.cos(6*(angles-delta)),-1,1))/6
    other=z[sel[6:]]
    top=other@n>0
    theta=np.arctan2(other@v,other@u)
    upper=np.mean(np.exp(3j*theta[top])) if top.any() else 0j
    lower=np.mean(np.exp(3j*theta[~top])) if (~top).any() else 0j
    return basis,n,dict(
        max_deg=np.degrees(residual.max()),
        anti_gap=err[sel[6]]-err[sel[5]],upper=top.sum(),
        phase_gap_deg=np.degrees(abs(np.angle(upper*np.conj(lower))))/3,
        order=min(abs(upper),abs(lower)))
def compare(B,n,d):
    tangent=d-n*(n@d)
    coeff=np.linalg.solve(B@B.T,B@tangent)
    # For a triangular basis of equal length the eigenvalues of BB^T/L² are
    # 1/2 and 3/2. Componentwise rounding gives squared error ≤3/4 in L units.
    # An integer outside this 3x3 stencil is at least 1.5 away in one coordinate.
    offsets=np.array(list(itertools.product(range(-1,2),repeat=2)))
    ret={}
    for label,s in [('A',0.),('B',1/3),('C',-1/3)]:
        delta=coeff-s
        near=np.rint(delta)+offsets
        ret[label]=np.linalg.norm((near-delta)@B,axis=1).min()
    return dict(height=abs(n@d),span=np.linalg.norm(tangent),**ret,
                A_first=int(ret['A']<min(ret['B'],ret['C'])))
def selftest():
    v=L*np.array([[1.,0.,0.],[.5,np.sqrt(.75),0.]])
    directions=np.arange(6)*np.pi/3
    basal=np.c_[np.cos(directions),np.sin(directions),np.zeros(6)]
    up=directions[::2]+np.pi/6
    cap=np.c_[np.cos(up)/np.sqrt(3),np.sin(up)/np.sqrt(3),np.full(3,np.sqrt(2/3))]
    x=L*np.vstack((np.zeros(3),basal,cap,cap*[1,1,-1]))
    rot=polar(np.random.default_rng(906).normal(size=(3,3)))
    for M in [np.eye(3),rot,-rot]:
        b,n,t=frame(x@M,0)
        assert t['upper']==3 and t['max_deg']<1.e-5 and t['phase_gap_deg']<1.e-5
        for h in [0.,1/3,-1/3]:
            q=compare(b,n,((np.array([3,-2])+h)@v)@M)
            assert q['A_first']==int(h==0) and min(q[j] for j in 'ABC')<1.e-12
            assert abs(max(q[j] for j in 'ABC')-L/np.sqrt(3))<1.e-12
@lru_cache(maxsize=10)
def source(tag,sg,step):
    f=np.load(P/'in'/(tag+'.npz'));x,y=f['x'],f['y']
    if sg:
        x=y[len(x):].copy();x=int(sg)*(x-x.mean(0))
        y=np.load(P/'final'/f'{tag}_{sg}_{step}.npz')['y']
    R=polar((x-x.mean(0)).T@(y[:len(x)]-y[:len(x)].mean(0)))
    return (x-x.mean(0))@R+y[:len(x)].mean(0),y
def run():
 selftest();obs=[]
 for filename in ['targets','g5_targets']:
    file=P/'out'/(filename+'.csv')
    if not file.exists():continue
    with file.open() as f:raw=list(csv.DictReader(f))
    for cut in ([1.4,2.3] if filename=='targets' else [0.,1.4,2.3]):
        selected={}
        for r in raw:
            if float(r['d'])<=cut or int(r['linked'])==0:continue
            route=r.get('route',r.get('path')).split()
            key=(r['tag'],r.get('sg',''),r.get('dt',''),int(r['c']))
            score=(len(route),int(r['a']),int(r['b']))
            if key not in selected or score<selected[key][0]:
                selected[key]=(score,route)
        for (tag,sg,step,c),(score,route) in sorted(selected.items()):
            root=int(route[0].split('/')[0]);x,y=source(tag,sg,step)
            _,_,end=frame(y,c)
            original=np.argsort(np.linalg.norm(x-x[root],axis=1))[1:13]
            terminal=np.argsort(np.linalg.norm(y-y[root],axis=1))[1:13]
            xa=x[original];ya=y[original]
            Q=polar((xa-xa.mean(0)).T@(ya-ya.mean(0)))
            local=(x-xa.mean(0))@Q+ya.mean(0)
            rms=np.sqrt(np.mean(np.sum((local[original]-ya)**2,axis=1)))
            overlap=len(set(terminal)&set(original))
            for method,arr in [('before',x),('after',y),('local12',local)]:
                basis,n,t=frame(arr,root)
                info=compare(basis,n,y[c]-arr[root])
                obs.append(dict(stage='G5' if sg else 'G4',tag=tag,sg=sg,dt=step,cut=cut,
                    c=c,a=score[1],b=score[2],root=root,edges=score[0]-1,method=method,shared12=overlap,rms12=rms,
                    **info,**{'source_'+k:v for k,v in t.items()},**{'target_'+k:v for k,v in end.items()}))
 if obs:
    with (P/'out/phase.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(obs[0]),lineterminator='\n');w.writeheader();w.writerows(obs)
 for stage,cut,method in sorted({(r['stage'],r['cut'],r['method']) for r in obs}):
    u=[r for r in obs if r['stage']==stage and r['cut']==cut and r['method']==method and r['dt'] in ('','0.004')]
    if not u:continue
    print(stage,cut,method,'A first',sum(r['A_first'] for r in u),'of',len(u),
        'median A vs nearest hollow',np.median([r['A'] for r in u]),
        np.median([min(r['B'],r['C']) for r in u]),'max phase gap',max(r['target_phase_gap_deg'] for r in u),
        'upper!=3',sum(r['target_upper']!=3 or r['source_upper']!=3 for r in u))
if __name__=='__main__':run()
