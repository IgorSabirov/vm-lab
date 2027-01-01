import numpy as np, itertools as it, sys, math, csv
from scipy.sparse import kron,eye,diags,csr_matrix
from scipy.sparse.linalg import expm_multiply
from scipy.linalg import eigvalsh
from pathlib import Path
root=Path(__file__).resolve().parents[1]
words=[x for x in range(128) if x.bit_count()==3]
occ=np.array([[(i>>j)&1 for j in range(7)]for i in words])
rev=np.array([words.index(int(f'{x:07b}'[::-1],2)) for x in words])
def index(z):return words.index(sum(1<<i for i in z))
ring=[(i,(i+1)%7)for i in range(7)]
chain=[(i,i+1)for i in range(6)]
def hopping(edges):
    A=np.zeros((35,35))
    for j,w in enumerate(words):
        for a,b in edges:
            if occ[j,a]!=occ[j,b]:A[j,words.index(w^((1<<a)+(1<<b)))]=1.
    return A
def shell(N):
    return np.array([(x,y,k-x-y)for k in range(N+1) for x in range(k,-1,-1)for y in range(k-x,-1,-1)],int)
def Hmat(R,edges,N,omega=(1.,1.,1.),J=1.,g=.5):
    f=shell(N);nf=len(f);ind={tuple(p):j for j,p in enumerate(f)}
    A=kron(csr_matrix(J*hopping(edges)),eye(nf),format='csr')+diags(np.tile(f@omega,35))
    load=occ@R
    for h in range(3):
        q=np.flatnonzero(f[:,h])
        l=[ind[tuple(v)]for v in f[q]-np.eye(3,dtype=int)[h]]
        O=csr_matrix((np.sqrt(f[q,h]),(l,q)),shape=(nf,nf))
        A+=kron(diags(g*load[:,h]),O+O.T,format='csr')
    A=A.tocsr();A.eliminate_zeros();A.sort_indices()
    return A,f
def states(keys):
    sec=[]
    for k in keys:
        if k=='D':sec.append(np.ones(35)/np.sqrt(35));continue
        w=index([(i+int(k[0]))%7 for i in (0,2,4)])
        w2=index([(i+int(k[0]))%7 for i in (2,4,6)])
        sec.append((np.eye(35)[w]+(1 if k[-1]=='+' else -1)*np.eye(35)[w2])/np.sqrt(2))
    return np.stack(sec,axis=1)
def write(p,rows):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    with open(p,'w') as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
def norm(v):return v/np.linalg.norm(v)
def rotz(u):
    z=norm(np.array(u,dtype=float));x=norm(np.cross([0.,1.,0.],z));return np.array([x,np.cross(z,x),z])
def form(case):
    E=ring;freq=(1.,1.,1.);J=1.;g=.5
    if case=='line':return np.outer((np.arange(7)-3)/3,[1.,0.,0.]),chain,freq,J,g
    t=(np.arange(7)-3)*2*np.pi/7
    if case in ('C7','Cs','C2','C1'):
        phi=dict(C7=0,Cs=0,C2=np.pi/2,C1=.17)[case]
        R=np.array([np.cos(t),np.sin(t),(.5 if case!='C7' else 0)*np.cos(2*t+phi)]).T
    elif case=='layer':
        R=np.array([(0,0,0),(1,-1,0),(1,0,-1),(0,1,-1),(-1,1,0),(-1,0,1),(0,-1,1)],float)
    else:
        label=case if case[0]=='R' or case=='A' else 'B'
        row=next(x for x in csv.DictReader(open(root/'original/polygons.csv')) if x['label']==label)
        R=np.array([[float(row['p'+str(i)+a])for a in 'xyz'] for i in range(7)])
        if case in ('rot','envrot'):R=R@rotz([3,5,7]).T
        if case.startswith('env'):freq=(1.,1.,1.4)
        if case=='mirror':R[:,2]*=-1
        if case=='noJ':J=0.
        if case=='nog':g=0.
    return R-R.mean(0),E,freq,J,g
def build(case,N):
    R,E,omega,J,g=form(case)
    return Hmat(R,E,N,omega,J,g)
def source(keys,f):
    Y=np.zeros((35*len(f),len(keys)))
    Y[::len(f)]=states(keys)
    return Y
def prop(A,Y,dt):
    # Exponential action, independent of eigenspace degeneracies.
    return expm_multiply((-1j*dt)*A,Y,traceA=-1j*dt*A.diagonal().sum())
def ent(p):
    p=np.atleast_1d(p);p=p[p>1.e-14];return float(-np.dot(p,np.log2(p)))
def binary(p):return ent(np.array([p,1-p]))
def den(A):return A@A.conj().T
def dist(A,B):
    # Distances between field density operators via QR in the span of their columns.
    V=np.concatenate([A.T,B.T],axis=1)
    T=np.linalg.qr(V,mode='r');h=A.shape[0]
    return abs(eigvalsh(den(T[:,:h])-den(T[:,h:]))).sum()/2
def rank2(F): # one-particle and two-particle shell blocks
    return den(F[:,1:4].T),den(F[:,4:10].T)
def measures(F,f):
    G=den(F);p=abs(F)**2;norm2=p.sum()
    sh=np.bincount(f.sum(1),p.sum(0))
    s=ent(eigvalsh(G))
    z=p.sum(1)@occ
    return dict(norm_error=abs(norm2-1),tail=sh[-1],P0=sh[0],P1=sh[1],P2=sh[2],Peven=sh[::2].sum(),n=sh@np.arange(len(sh)),S=s,TC=sum(binary(v)for v in z)-s)
def contrast(X,Y,f):
    A=den(X);B=den(Y)
    P,Q=[np.bincount(f.sum(1),(abs(v)**2).sum(0))for v in (X,Y)]
    theta=den(np.vstack([X,Y]))/2
    return dict(Dmode=dist(X,Y),Dspin=abs(eigvalsh(A-B)).sum()/2,TVshell=abs(P-Q).sum()/2,delta0=P[0]-Q[0],delta1=P[1]-Q[1],deltaeven=P[::2].sum()-Q[::2].sum(),
        Icount=ent((P+Q)/2)-(ent(P)+ent(Q))/2,Holevo=ent(eigvalsh(theta))-(ent(eigvalsh(A))+ent(eigvalsh(B)))/2)
