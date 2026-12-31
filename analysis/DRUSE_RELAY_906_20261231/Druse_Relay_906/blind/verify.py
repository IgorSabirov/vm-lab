"""Anonymous geometry of 13-site neighbourhoods. No imports from experiment code."""
from pathlib import Path
from itertools import combinations
import numpy as np, csv, hashlib
from scipy.spatial.transform import Rotation
FILE=Path(__file__).resolve().parent.parent/'cavity'/'out'/'validation.npz'
SIX=np.array(list(combinations(range(12),6)))
height=np.repeat([-np.sqrt(2/3),0,np.sqrt(2/3)],[3,6,3])
def ideal(hcp):
    def ring(phi,n,z):
        a=phi+2*np.pi*np.arange(n)/n
        return np.c_[np.cos(a)*np.sqrt(1-z*z),np.sin(a)*np.sqrt(1-z*z),np.full(n,z)]
    return np.vstack([ring(0,6,0),ring(np.pi/6,3,height[0]),ring((1 if hcp else -1)*np.pi/6,3,height[-1])])
def pairs(u):return np.sort((u@u.T)[np.triu_indices(12,1)])
P,Q=pairs(ideal(True)),pairs(ideal(False))
def classify(x):
    assert x.shape==(13,3)
    r=np.linalg.norm(x-x.mean(0),axis=1)
    i=r.argmin()
    u=np.delete(x,i,axis=0)-x[i]
    u/=np.linalg.norm(u,axis=1)[:,None]
    A=np.mean(np.min(np.sum((u[:,None]+u[None,:])**2,axis=2),axis=1))/2
    # Explore every six-point equator independently of the final angular score.
    v=u[SIX];N=np.linalg.eigh(v.transpose(0,2,1)@v)[1][:,:,0]
    cost=np.mean((np.sort(N@u.T,axis=1)-height)**2,axis=1)
    j=cost.argmin();n=N[j];perm=np.argsort(u@n)
    p=np.eye(3)[np.abs(n).argmin()];a=np.cross(n,p);a/=np.linalg.norm(a)
    b=np.cross(n,a)
    w=(u@a+1j*(u@b))[perm]
    z=np.exp(3j*np.angle(w))
    m,l=z[:3].mean(),z[-3:].mean()
    C=(m*l.conjugate()).real
    d=pairs(u)
    H=np.linalg.norm(d-P);F=np.linalg.norm(d-Q)
    return dict(center=i,center_gap=np.sort(r)[1]-r[i],A=A,axis_err=np.sqrt(cost[j]),C=C,H_dist=H,F_dist=F,
                Aplus=int(A>1/24),Cplus=int(C>0),Pplus=int(H<F))
def save(filename,rows):
    with open(Path(__file__).with_name(filename),'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def main():
    assert hashlib.sha256(FILE.read_bytes()).hexdigest()=='9b71cfd6633e85ec732ccb01666ef5e7fbd9505ff6b894353e6451f7c12736bb'
    archive=np.load(FILE,allow_pickle=False)
    roots=[str(k)+v for k in range(4) for v in 'mp']
    assert set(archive)=={f'{r}_{b}_{j}' for r in roots for b in (4,5) for j in range(4)}
    rng=np.random.default_rng(39162)
    for hcp in (True,False):
        c=classify(np.vstack([ideal(hcp),np.zeros(3)]))
        assert abs(c['A']-int(hcp)/12)<1.e-12 and abs(c['C']-(2*int(hcp)-1))<1.e-12
        assert all(c[s+'plus']==hcp for s in 'ACP')
    rows=[]
    for key in sorted(archive.files):
        X=archive[key][:,-13:,:];assert X.shape==(3,13,3)
        for t,x in enumerate(X,1):
            c=classify(x)
            alt=classify(x[rng.permutation(13)]@Rotation.random(random_state=rng).as_matrix()+rng.normal(size=3))
            diff=max(abs(c[k]-alt[k]) for k in c if k!='center')
            assert diff<1e-10
            root,b,j=key.split('_');truth=int(int(j) in (0,3))
            ok={s+'ok':int(c[s+'plus']==truth) for s in 'ACP'}
            rows.append(dict(key=key,root=root,b=int(b),j=int(j),stage=t,trueplus=truth,**c,**ok,rigid_err=diff))
    save('blind.csv',rows)
    summary=[]
    for st in [1,2,3]:
        a=[u for u in rows if u['stage']==st]
        for s in 'ACP':
            cnt=lambda r,b:sum(u[s+'ok'] for u in a if u['root']==r and u['b']==b)
            v=np.array([[cnt(r,b) for b in [4,5]] for r in roots])
            tp=sum(u[s+'ok'] for u in a if u['trueplus'])
            summary.append(dict(stage=st,test=s,correct=v.sum(),total=len(a),TP=tp,TN=v.sum()-tp,perfect_blocks=(v==4).sum(),roots_above_half=(v.sum(1)>4).sum(),**dict(zip(roots,v.sum(1)))))
        print(st,'wrong',[(u['key'], ''.join(s for s in 'ACP' if not u[s+'ok'])) for u in a if not all(u[s+'ok'] for s in 'ACP')])
    save('scores.csv',summary)
    # Read the original tabulation only after both geometry outputs are finished.
    with FILE.with_suffix('.csv').open() as f:
        ref={(q['tag'],int(q['b']),int(q['j']),int(q['g'])):q for q in csv.DictReader(f) if int(q['g'])}
    assert len(ref)==len(rows)
    err=[]
    for row in rows:
        r=ref[row['root'],row['b'],row['j'],row['stage']]
        err.append(abs(row['A']-float(r['A'])))
        assert row['Aok']==int(r['blind'])
    assert max(err)<1.e-12
    print('max A residual',max(err))
    print('max rigid error',max(q['rigid_err'] for q in rows))
if __name__=='__main__':main()
