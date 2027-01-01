"""Closed feedback on the shape graph. Quotient by translations, numbered oriented rings."""
from core import *
import json
sys.path.insert(0,str(root/'original'))
import volume
from collections import Counter
from scipy.sparse import coo_matrix
from math import sqrt
def rim():
    return tuple(map(tuple, json.load(open(root/'original/rewiring_positions.json'))[0]['first_ring']))
def recenter(r):
    if r[0]==(0,0,0):return r
    return tuple(tuple(a-b for a,b in zip(v,r[0])) for v in r)
def moves(r,kind):
    for i in range(7):
        # Removable corner iff chords are nearest neighbours, exactly as in volume.py
        for p in sorted(set(volume.faces(r[i-1],r[(i+1)%7],kind))-set(r)):
            yield i,recenter(r[:i]+(p,)+r[i+1:])
def graph(kind):
    frames=[rim()];ids={frames[0]:0};edges=[]
    for j,r in enumerate(frames):
        for i,u in moves(r,kind):
            if u not in ids:ids[u]=len(frames);frames.append(u)
            edges.append((j,ids[u],i))
    pts=np.asarray(frames)
    assert np.all(((pts-np.roll(pts,1,1))**2).sum(2)==2)
    assert all(len(set(r))==7 for r in frames)
    a,b,i=np.array(edges).T;E=[]
    for k in range(7):
        m=i==k
        A=coo_matrix((np.ones(m.sum()),(a[m],b[m])),shape=(len(frames),)*2).tocsr()
        assert (A-A.T).nnz==0 and A.diagonal().sum()==0
        E.append(A)
    return pts,E
def classify(X):
    D=((X[:,:,None,:]-X[:,None,:,:])**2).sum(3)
    ix=np.moveaxis(np.array([[(k+s*j)%7 for j in range(7)]for k in range(7)for s in [1,-1]]),0,1).T
    lut={tuple(int(row['d2_'+str(j)+'_'+str(i)])for j in (2,3)for i in range(7)):row for row in csv.DictReader(open(root/'original/polygons.csv'))}
    select=np.concatenate([D[:,ix,np.roll(ix,-k,axis=1)]for k in [2,3]],axis=2)
    labels=[lut[min(map(tuple,r))]for r in select]
    return np.array([int(x['rank'])==3 for x in labels]),np.array([int(x['chiral'])==1 for x in labels]),[x['label'] for x in labels]
def ham(E,g=.5,J=1.,always=False):
    A=kron(csr_matrix(J*hopping(ring)),eye(E[0].shape[0]),format='csr')
    for i,adj in enumerate(E):
        A+=kron(diags(np.ones(35)if always else occ[:,i].astype(float)),g*adj,format='csr')
    A.eliminate_zeros()
    assert (A-A.T).nnz==0
    return A
def spinstate(Y):
    Z=Y.reshape(35,-1);return den(Z)
def getmeasures(Y,full,chiral):
    R=[];P=[];m={}
    for k,c in enumerate(['plus','minus']):
        z=Y[:,k].reshape(35,-1);G=den(z);p=(abs(z)**2).sum(0);S=ent(eigvalsh(G));e=G.diagonal().real@occ
        assert abs(p.sum()-1)<2e-11
        m.update({c+'_'+key:v for key,v in dict(Vol=p[full].sum(),chi=p[chiral].sum(),stay=p[0],S=S,TC=sum(binary(u)for u in e)-S,N0=e[0]).items()})
        P.append(p);R.append(G)
    a,b=P
    Z=Y.T.reshape(70,-1)
    G=den(Z)
    d,V=np.linalg.eigh(G)
    m['Dshape']=dist(Z[:35],Z[35:])
    m['Dspin']=abs(eigvalsh(R[0]-R[1])).sum()/2
    m['TVshape']=abs(a-b).sum()/2
    m['Ishape']=ent((a+b)/2)-(ent(a)+ent(b))/2
    m['Holevo']=ent(d/2)-(m['plus_S']+m['minus_S'])/2
    p,q=m['plus_Vol'],m['minus_Vol']
    def information(p,q):
        mean=(p+q)/2
        if mean<1.e-14 or mean>1-1.e-14:return 0.
        def v(x):return (1+x)*math.log1p(x)+(1-x)*math.log1p(-x) if abs(x)<1 else 2*math.log(2)
        return (mean*v((p-q)/2/mean)+(1-mean)*v((p-q)/2/(1-mean)))/(2*math.log(2))
    m['Irank']=information(p,q)
    m['Ichange']=information(a[0],b[0])
    if m['Ishape']<1e-14:m['Ishape']=m['Ichange']

    assert m['Dshape']>=m['TVshape']-1e-11
    return m
def run(kind,out):
    X,E=graph(kind);full,chiral,labels=classify(X)
    np.savez_compressed(out/(kind+'.npz'),coordinates=X,label=np.array(labels),rank=2+full.astype(int),chiral=chiral)
    snap={};illustrations=[]
    # For each time, select actual high-probability outcomes within rank 3 as display examples.

    print(kind,len(X),sum(A.nnz for A in E)//2,sum(full),sum(chiral),Counter(labels),flush=True)
    V=source(['0+','0-'],X)
    rows=[];back=[]
    for desc,g,J,al in [('active',.5,1,False),('nohop',.5,0,False),('factor',.5,1,True)]:
        H=ham(E,g,J,al)
        W=V.copy()
        times=np.arange(9)/4 if desc=='active' else [0.,.5,1.]
        s=0
        for t in times:
            if t>0:W=prop(H,W,t-s)
            s=t
            m=getmeasures(W,full,chiral)
            if desc=='active':
                if t in (.5,1.,1.5,2.):snap[t]=W.copy()
                if kind=='fcc':
                    for j in (0,1):
                        p=(abs(W[:,j].reshape(35,-1))**2).sum(0)
                        for tag,mask in [('all',np.ones(len(X),bool)),('volume',full),('chiral',chiral)]:
                            z=0 if t==0 else np.argmax(p*mask)
                            illustrations.append(dict(t=t,sign='+-'[j],selection=tag,idx=int(z),prob=float(p[z]),label=labels[z],points=X[z].tolist()))

                if t==1.:
                    echo=prop(H,W,-1.)
                    inv=prop(H,V,-1.)
                    eps=np.max(np.linalg.norm(echo-V,axis=0));teps=np.max(np.linalg.norm(inv-W.conj(),axis=0))
                    assert eps<1e-10 and teps<1e-10
                    print('echo, reversal',eps,teps,flush=True)
                    write(out/('reverse_'+kind+'.csv'),[dict(geometry=kind,dim=H.shape[0],nnz=H.nnz,echo=eps,time_conjugacy=teps)])
            else:assert m['Dshape']<1.e-10 and m['TVshape']<1.e-10
            rows.append(dict(kind=kind,control=desc,t=t,**m))
            print(desc,t,*[round(float(m[x]),9)for x in ['plus_Vol','minus_Vol','plus_chi','plus_S','Dshape','TVshape','Ishape','Irank']],flush=True)
        if desc=='active':
            # Apply a geometry-only phase. It preserves all position probabilities and the spin marginal at the pulse.
            Z=snap[1.].copy().reshape(35,len(X),2);Z[:,1:]*=-1;Z=Z.reshape(-1,2)
            for t in [1.,1.5,2.]:
                if t>1.:Z=prop(H,Z,.5)
                for k in [0,1]:
                    delta=spinstate(Z[:,k])-spinstate(snap[t][:,k]);q=abs(eigvalsh(delta)).sum()/2
                    back.append(dict(kind=kind,t=t,word='+-'[k],Dspin=q,dN0=delta.diagonal().real@occ[:,0]))
                    if t==1.:assert q<1.e-11
            write(out/('pulse_'+kind+'.csv'),back)
        write(out/('move_'+kind+'.csv'),rows)
    if kind=='fcc':(out/'examples.json').write_text(json.dumps(illustrations))
if __name__=='__main__':
    out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
    for kind in ('layer','fcc'):run(kind,out)
