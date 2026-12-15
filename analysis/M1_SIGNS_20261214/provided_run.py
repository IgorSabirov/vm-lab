import numpy as np
from numpy.polynomial.hermite_e import hermegauss
d=np.load('input/all7.npz')
u=np.array([1,-1,1,-1,1,-1,0])
key='22.84973078062173'
M=d[key][::2]  # (7,14) all angles? wait M is 14x14, [::2] is 7 angle rows, all 14 input quad
print('M', M.shape)
# their code: M=d[key][::2][u!=0] so rows of differing angles only
Mu=M[u!=0]
print('Mu', Mu.shape)
C=(Mu[:,::2]-1j*Mu[:,1::2])/np.sqrt(2)
Y=d[key+'K0.0'][::2,::2][u!=0][:,u!=0]
V=.5*Mu@Mu.T+Y
print('V', V.shape, 'C', C.shape)
h=1/np.sqrt(np.diag(V))
S=V*np.outer(h,h)
Cn=h[:,None]*C

def gh(C,R,u,n,factor):
    m=C.shape[0]
    xs,ws=hermegauss(n)
    ws=ws/np.sqrt(2*np.pi)
    E=R-np.eye(m)
    # vectorized in chunks
    total=0j
    # use mesh for small n
    grids=np.meshgrid(*([xs]*m), indexing='ij')
    t=np.stack([g.ravel() for g in grids],1)
    wgrids=np.meshgrid(*([ws]*m), indexing='ij')
    w=np.prod(np.stack([g.ravel() for g in wgrids],1),1)
    w=w/np.prod(t,1)
    quad=np.einsum('ia,ab,ib->i', t, E, t)
    weight=w*np.exp(-0.5*quad)
    r=t@C
    pos=u[u!=0]>0  # not this
    # u is full 7
    z=np.prod(r[:,np.where(u>0)[0]].conj(),1)*np.prod(r[:,np.where(u<0)[0]],1)
    imag=np.sum(weight*z.imag)
    return -factor*2*imag

fac=(2/np.pi)**3
# n=4 may be enough
for n in (4,6):
    s=gh(Cn,S,u,n,fac)
    print('n', n, 'contrast', s)
import numpy as np, itertools, csv
from numpy.polynomial.hermite_e import hermegauss
d=np.load('input/all7.npz')
om=d['omega']
pairs={'135/246':np.array([1.,-1,1,-1,1,-1,0.]),
       '156/237':np.array([1.,-1,-1,0.,1,1,-1.])}
targets={'135/246':float(d['targets'][0]), '156/237':float(d['targets'][1])}
time_keys=[]
for k in d.files:
    if 'K' in k or '_' in k or k in ('omega','targets'):
        continue
    time_keys.append((float(k), k))
time_keys.sort()
nodes={}
for m in (2,4,6):
    xs,ws=hermegauss(4)
    ws=ws/np.sqrt(2*np.pi)
    grids=np.meshgrid(*([xs]*m), indexing='ij')
    t=np.stack([g.ravel() for g in grids],1)
    wgrids=np.meshgrid(*([ws]*m), indexing='ij')
    w=np.prod([g.ravel() for g in wgrids],0)/np.prod(t,1)
    nodes[m]=(t,w)
fac={m:(2/np.pi)**(m/2) for m in (2,4,6)}

def contrast(C,V,u):
    m=C.shape[0]
    if m==0 or m%2==1:
        return 0.0
    h=1/np.sqrt(np.diag(V))
    S=V*np.outer(h,h)
    Cn=h[:,None]*C
    t,w=nodes[m]
    E=S-np.eye(m)
    quad=np.einsum('ia,ab,ib->i', t, E, t)
    weight=w*np.exp(-0.5*quad)
    r=t@Cn
    z=np.prod(r[:,u>0].conj(),1)*np.prod(r[:,u<0],1)
    return float(-fac[m]*2*np.sum(weight*z.imag))

def coupled(key, mask):
    M=d[key][::2][mask]
    C=(M[:,::2]-1j*M[:,1::2])/np.sqrt(2)
    Y=d[key+'K0.0'][::2,::2][np.ix_(mask,mask)]
    V=.5*M@M.T+Y
    return C,V

def free(mask, t):
    idx=np.flatnonzero(mask)
    C=np.zeros((len(idx),7), complex)
    for a,j in enumerate(idx):
        C[a,j]=np.exp(-1j*om[j]*t)/np.sqrt(2)
    return C, 0.5*np.eye(len(idx))

rows=[]
for name,u in pairs.items():
    tstar=targets[name]
    kstar=[k for t,k in time_keys if abs(t-tstar)<1e-8][0]
    best={2:[0,None,None],4:[0,None,None]}
    for bits in itertools.product([0,1], repeat=7):
        mask=np.array(bits, dtype=bool)
        m=int(mask.sum())
        if m==0: continue
        sites=''.join(str(i+1) for i in np.flatnonzero(mask))
        if m%2==0 and m<=6:
            dc=contrast(*coupled(kstar, mask), u)
            df=contrast(*free(mask, tstar), u)
        else:
            dc=df=0.0
        rows.append((name,tstar,m,sites,dc,df))
    for t,key in time_keys:
        for m in (2,4):
            for comb in itertools.combinations(range(7), m):
                mask=np.zeros(7, dtype=bool); mask[list(comb)]=True
                dc=contrast(*coupled(key, mask), u)
                if abs(dc)>best[m][0]:
                    best[m]=[abs(dc), t, ''.join(str(i+1) for i in comb)]
    print('BEST', name, best, flush=True)

with open('results/user_tstar.csv','w') as f:
    w=csv.writer(f)
    w.writerow(['pair','t','m','sites','contrast_board','contrast_free'])
    w.writerows(rows)
print('--- nonzero at t* ---')
for r in rows:
    if abs(r[4])>1e-10 or abs(r[5])>1e-10:
        print('%s m=%d sites=%s board=%.6e free=%.6e'%(r[0], r[2], r[3], r[4], r[5]))
import numpy as np
from numpy.polynomial.hermite_e import hermegauss
d=np.load('input/all7.npz')
om=d['omega']
pairs={'135/246':np.array([1.,-1,1,-1,1,-1,0.]),
       '156/237':np.array([1.,-1,-1,0.,1,1,-1.])}
xs,ws=hermegauss(4); ws=ws/np.sqrt(2*np.pi)
m=6
grids=np.meshgrid(*([xs]*m), indexing='ij')
t=np.stack([g.ravel() for g in grids],1)
wgrids=np.meshgrid(*([ws]*m), indexing='ij')
w=np.prod([g.ravel() for g in wgrids],0)/np.prod(t,1)
fac=(2/np.pi)**3
def contrast(C,V,u):
    h=1/np.sqrt(np.diag(V)); S=V*np.outer(h,h); Cn=h[:,None]*C
    E=S-np.eye(6)
    quad=np.einsum('ia,ab,ib->i', t, E, t)
    weight=w*np.exp(-0.5*quad)
    r=t@Cn
    z=np.prod(r[:,u>0].conj(),1)*np.prod(r[:,u<0],1)
    return float(-fac*2*np.sum(weight*z.imag))
for name,u in pairs.items():
    mask=u!=0
    for label in ('360.0','719.312','180.0'):
        M=d[label][::2][mask]
        C=(M[:,::2]-1j*M[:,1::2])/np.sqrt(2)
        Y=d[label+'K0.0'][::2,::2][np.ix_(mask,mask)]
        V=.5*M@M.T+Y
        print(name, label, 'six', contrast(C,V,u))
