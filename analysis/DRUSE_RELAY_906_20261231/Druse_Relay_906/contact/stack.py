from experiment import *
def axis(n):
    a=np.eye(3)[abs(n).argmin()]
    a=a-n*(n@a);a=a/np.linalg.norm(a)
    return np.array([a,np.cross(n,a),n]).T
def psi(x,B):
    y=x@B
    pairs=cKDTree(y).query_pairs(1.35,output_type='ndarray')
    a,b=y[pairs[:,0]],y[pairs[:,1]]
    z=b-a
    z*=np.sign(z[:,2:3])
    w=z[:,0]+1j*z[:,1]
    mask=(z[:,2]>.55)&(abs(w)>.30)
    out=[]
    for s in (1,-1):
        h=w[mask&(s*a[:,2]>.45)&(s*b[:,2]>.45)]
        out.append((np.mean((h/abs(h))**3) if len(h) else 0j,len(h)))
    return out
def score(k):return .5+.5*np.sign(k)
def contact(y,B,ref,j):
    row={};q=psi(y,B)
    for k,side in enumerate(['top','low']):
        a,c=q[k]
        p=(a*ref[k][0].conjugate()).real/abs(ref[k][0])
        row.update({side:p,'bonds_'+side:c,'real_'+side:a.real,'imag_'+side:a.imag,'ok_'+side:score(p*(-1 if j&(1<<k) else 1))})
    P=-(q[0][0]*q[1][0].conjugate()).real
    return dict(**row,P=P,ok_rel=score(P*(1 if j in (0,3) else -1)))
def sheet(y):
    _,_,_,_,_,ix,n=look(y)
    if not len(ix):return 0,0,''
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial.distance import cdist
    x=y[ix]
    v=x[None,:,:]-x[:,None,:]
    z=np.abs((v*n[:,None,:]).sum(2))<.55
    adj=(cdist(x,x)<=1.35)&(np.abs(n@n.T)>=np.cos(np.deg2rad(12)))&z&z.T
    _,L=connected_components(adj,directed=False)
    count=np.bincount(L)
    return len(ix),count.max(),ids(ix[L==count.argmax()])
def file(fname):
    tag,b,j=fname.stem.split('_');j=int(j);series=fname.parent.name
    w=np.load('inputs/'+('L' if series.startswith('large') else '')+tag+'.npz')
    q=np.load(fname)
    n=w['n'];B=axis(n);xi=w['x'][j];m=len(xi);ref=psi(w['x'][0],B)
    a=contact(xi,B,ref,j)
    assert min(a['ok_top'],a['ok_low'],a['ok_rel'])==1
    rr=[]
    def add(t,u,f):
        v=contact(f,B,ref,j)
        rr.append(dict(root=tag,b=int(b),j=j,t=t,stage=u,**v))
    X=q['x']
    for h,y in enumerate(X):
        R,d,_=fit(xi,y[:m]) if h else (np.eye(3),np.zeros(3),0.)
        add(6*h,'grow',y[m:]@R+d)
    z=y[m:];a=largest(z)
    for h,f in enumerate(q['F']):
        H,l,_=reg(z,f,a)
        add(round(60+h*1.2,2),'cut',(f@H+l)@R+d)
    k,t,p=sheet(f)
    return rr,dict(root=tag,b=int(b),j=j,allD=k,sheet=t,sheet3=int(t>=3),members=p)
def run_stack(series,workers=1):
    files=sorted((Path(os.environ.get('STATE','state'))/series).glob('*.npz'))
    with ProcessPoolExecutor(workers) as pool:
        data=list(pool.map(file,files))
    if data:
        savecsv('results/psi_'+series+'.csv',[r for rows,sg in data for r in rows])
        savecsv('results/blind_'+series+'.csv',[sg for rows,sg in data])
if __name__=='__main__':
    for s in sys.argv[1:]:run_stack(s,int(os.environ.get('WORKERS','1')))
