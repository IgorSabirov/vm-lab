"""Independent checks using invariant contractions and the boost rapidity."""
from pathlib import Path
import sys,json,itertools,csv,numpy as np
from scipy.stats import kstest
from sim import cm,accept
D=Path(sys.argv[1])
rows=[]
pairs=list(itertools.combinations(range(4),2))
def ip(x,y):
    return x[...,0]*y[...,0]-(x[...,1:]*y[...,1:]).sum(-1)
m=139.57039;mn=134.9768
Et=np.hypot(m,345.)+np.hypot(m,343.)
W=np.sqrt(Et*Et-4)
E0=W/2;q=np.sqrt(E0**2-mn**2);lo=(E0-q)/2;hi=(E0+q)/2
for model in ['flat','P2']:
    data=np.load(D/(model+'_pairs.npz'))
    example=None
    for s in [1,-1]:
        key='plus' if s==1 else 'minus'
        paired=data['lab_'+key]
        for category,k in [('paired',paired),('independent',np.load(D/(model+'_'+key+'.npz'))['lab'])]:
            w=k.sum(1)[:,None]
            E=ip(k,w)/np.sqrt(ip(w,w))
            eta=np.arctanh(2*s/Et)
            pz=k[:,:,3]*np.cosh(eta)-k[:,:,0]*np.sinh(eta)
            C=cm(k)
            errE=abs(E-C[:,:,0]).max()
            errz=abs(np.prod(pz/E,axis=1)-np.prod(C[:,:,3]/C[:,:,0],axis=1)).max()
            e_cos=0;e_mass=0
            for i,j in pairs:
                t=ip(k[:,i],k[:,j])
                c=1-t/(E[:,i]*E[:,j])
                c2=(C[:,i,1:]*C[:,j,1:]).sum(1)/(C[:,i,0]*C[:,j,0])
                # photon pair mass via the unit sphere chord, no subtraction of large E²
                mass=np.sqrt(np.maximum(0,2*t))
                chord=np.linalg.norm(C[:,i,1:]/C[:,i,:1]-C[:,j,1:]/C[:,j,:1],axis=1)
                e_mass=max(e_mass,abs(mass-chord*np.sqrt(E[:,i]*E[:,j])).max())
                e_cos=max(e_cos,abs(c-c2).max())
            p=kstest((E[:,0]-lo)/(hi-lo),'uniform',method='asymp').pvalue if category=='independent' else None
            rows.append(dict(model=model,category=category,sign=s,dE_MeV=errE,dM_MeV=e_mass,dcos=e_cos,
                dprod=errz,Elo=lo,Ehi=hi,p_uniform=p))
            assert errE<1e-8 and e_mass<1e-8 and e_cos<1e-9 and errz<1e-9
            assert p is None or p>.001/4
    p,n=data['lab_plus'],data['lab_minus']
    only=accept(p)&~accept(n)
    j=int(np.flatnonzero(only)[0])
    with (D/(model+'_example.csv')).open('w') as f:
        wr=csv.writer(f);wr.writerow('pair_index sign frame gamma E px py pz costheta passes'.split())
        for s,k in [(1,p),(-1,n)]:
            for frame,h in [('lab',k[j]),('CM',cm(k[j:j+1])[0])]:
                for i,x in enumerate(h):
                    wr.writerow([j,s,frame,i+1,*x,x[3]/x[0],int(x[0]>30 and abs(x[3])<.9*x[0])])
with (D/'validate.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

