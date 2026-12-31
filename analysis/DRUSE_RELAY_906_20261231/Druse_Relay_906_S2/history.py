"""Replay only the per-block thermostat factors in a counterfactual system."""
from run import *
from dry import conditions,drypath
from observe import preserved
import ctypes as ct
import tempfile,subprocess,csv
def build(folder):
    src=Path('LJfast/md.cpp').read_text()
    old='factor=sqrt(1+(j<=warm?alpha:.6)*(target/T-1));'
    arg='double*vs,double*th){'
    assert src.count(old)==src.count(arg)==1
    src=src.replace(old,'factor=factors[j-1];').replace(arg,'double*vs,double*th,const double*factors){')
    code=Path(folder)/'replay.cpp';so=Path(folder)/'replay.so'
    code.write_text(src)
    subprocess.run(['g++','-O3','-std=c++17','-march=native','-ffp-contract=off','-fno-math-errno','-shared','-fPIC',str(code),'-o',str(so)],check=True)
    lib=ct.CDLL(str(so))
    p=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    i,d=ct.c_int,ct.c_double
    lib.run_lj.argtypes=[i,p,p,d,i,i,i,i,d,d,p,p,p,p];lib.run_lj.restype=i
    return lib
def trial(x,v,a):
    X=np.empty((11,len(x),3));V=np.empty_like(X)
    th=np.empty((250,7))
    assert a.shape==(250,) and (a>0).all()
    code=driver.run_lj(len(x),x,v,.004,60,250,25,225,.215,.62,X,V,th,np.ascontiguousarray(a))
    assert code==0 and np.array_equal(a,th[:,1]) and np.isfinite(X).all()
    return X,V[-1],th
def simulate(t):
    root,b,j,h,s=t
    with np.load(file(t)) as f:full=f['x'];last=f['v'];th=f['th']
    with np.load(drypath(t)) as f:v=f['v0'];normal=f['x']
    m=len(v);x=full[0,:m]
    assert np.array_equal(normal[0],x)
    start=initial(root,b,j,s)
    assert np.array_equal(start[1][:m],v)
    same=''
    if s=='CS' and j in [0,3]:
        A,B,C=trial(start[0],start[1],th[:,1])
        assert all(g.tobytes()==z.tobytes() for g,z in [(A,full),(B,last),(C,th)])
        same=digest(A,B,C)
    X,last0,tr=trial(x,v,th[:,1])
    path=OUT/'history'/(label(t)+'.npz')
    path.parent.mkdir(parents=True,exist_ok=True)
    np.savez(path,x=X,v=last0,th=tr)
    sel=quartet(root,b,s)[7]
    pairs=cKDTree(x).query_pairs(1.35,output_type='ndarray')
    core=pairs[sel[pairs].all(1)];seed=ex.look(x)[5];rows=[]
    for i,z in enumerate(X):
        k=ex.look(z)[5];ii=np.intersect1d(seed,k)
        rows.append(dict(root=root,b=b,j=j,setting=s,t=6*i,m=m,D5init=len(seed),kept=preserved(z,pairs)/len(pairs),
                 core=preserved(z,core)/len(core),rms=ex.fit(x,z)[2],D5=len(k),ret=len(ii),ids=ex.ids(ii),
                 Tbefore=tr[25*i-1,2] if i else (v*v).sum()/(3*m-3),wet_replay_hash=same if i==10 else ''))
    return rows

if __name__=='__main__':
    data=[]
    with tempfile.TemporaryDirectory() as tmp:
        driver=build(tmp)
        for i,t in enumerate(conditions(),1):
            data+=simulate(t)
            if i%16==0:print('history',i,flush=True)
    assert sum(bool(r['wet_replay_hash']) for r in data)==16
    ex.savecsv(OUT/'results'/'history.csv',data)
    for s,k in product(['CS','CM','CL'],[0,1]):
        a=[r for r in data if r['setting']==s and r['t']==60 and int(r['j'] in [0,3])==k]
        print(s,'03' if k else '12',len(a),np.mean([r['core']for r in a]),sum(r['D5init'] for r in a),sum(r['ret'] for r in a),flush=True)
