from common import *
# New arithmetic control. Same physical constants, double input/output,
# extended precision integration & accumulation. Keep every old result.
assert np.finfo(np.longdouble).nmant>=63
with tempfile.TemporaryDirectory() as tmp:
    tmp=Path(tmp)
    code=(src/'guarded.cpp').read_text().replace('#include "active.cpp"',(src/'active.cpp').read_text().split('State rates')[0])
    head,tail=code.split('extern "C" int adaptive(')
    signature,body=tail.split('){',1)
    head=head.replace('double','long double').replace('const long double *A','const double *A').replace('std::clamp(dt-diff,0.,h)','std::clamp(dt-diff,0.L,h)')
    body=body.replace('double','long double').replace('std::min(hmax','std::min((long double)hmax').replace('-.125),.2,5.','-.125L),.2L,5.L')
    code=head+'extern "C" int adaptive('+signature+'){'+body
    cpp=tmp/'extended.cpp';cpp.write_text(code);so=tmp/'M.so'
    subprocess.run(['g++','-O3','-std=c++17','-shared','-fPIC','-fopenmp',str(cpp),'-o',str(so)],check=True)
    lib=c.CDLL(str(so))
    dirs=np.array([[1,0,0,0,0,0,0],[0,1,1,1,0,0,0],[0,0,0,0,1,1,1],[0,1,1,-2,0,0,0],[0,0,0,0,1,1,-2]],dtype=float)
    dirs[3:]/=np.sqrt(6)
    hs=np.array([.016,.008,.004])
    pts=np.vstack([X[-1],(X[-1]+dirs[None,:,None,:]*hs[:,None,None,None]*np.array([1,-1])[None,None,:,None]).reshape(-1,7)])
    r=np.array([integrate(pts,cap,lib) for cap in [.0008,.0004]])
    np.savez_compressed(out/'jets.npz',h=hs,pts=pts,series=r)
    rows=[]
    for k in [0,6,7]:
        Y=read(r[:,1:]-r[:,:1],k).reshape(2,3,5,2,-1)
        v=(Y[:,:,:,0]-Y[:,:,:,1])/2
        u=(Y[:,:,:,0]+Y[:,:,:,1])/2
        h=hs[None,:,None,None]
        J=np.concatenate([v[:,:,:3]/h,u[:,:,3:]/h**2,-np.sqrt(6)*v[:,:,3:]/h**3],axis=2).transpose(0,1,3,2)
        # Leading correction in h^2 by parity for analytic signals
        rr=(4*J[:,1:]-J[:,:-1])/3
        scale=np.linalg.norm(rr[1,1],axis=0)
        np.savez_compressed(out/('invariants'+str(k)+'.npz'),jets=J,estimates=rr,scale=scale)
        for n in [3,5,7]:
            mat=(rr/scale)[...,:n]
            delta=vals(mat[1,1]-mat[1,0])[0]
            solver=vals(mat[0,1]-mat[1,1])[0]
            sing=vals(mat[1,1])
            rows.append([k or 'Y',n,sing[-1],delta,solver,int(sum(sing>10*max(delta,solver)))])
    write('invariants.csv','map columns weakest step_change solver_change rank10',rows)
