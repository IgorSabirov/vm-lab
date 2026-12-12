from common import *
with tempfile.TemporaryDirectory() as tmp:
    so=Path(tmp)/'ind.so'
    subprocess.run(['g++','-O3','-std=c++17','-shared','-fPIC','-fopenmp',str(Path(__file__).with_suffix('.cpp')),'-o',str(so)],check=True)
    lib=c.CDLL(str(so))
    lib.check.argtypes=[np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')]*2
    r=np.empty((3,2,24,2))
    x=np.load(out/'seven.npz')['points']
    assert not lib.check(x,r)
    np.savez_compressed(out/'midpoint.npz',points=x,period_speed=r)
    reference=np.load(out/'extended.npz')['period_speed'][-1,-2:,:24]
    a=np.concatenate([r,reference[None]])
    digits=read(a[:,:,:8]-m['mean'][:16].reshape(8,2),7)*1e12
    write('midpoint_digits.csv','step side coordinate Z_ps rounded_ps',[[h,j,k,v,int(np.rint(v))] for i,h in enumerate([2000,1000,500,'DOP200']) for j in range(2) for k,v in enumerate(digits[i,j])])
    rows=[]
    for k in [7,0]:
        w=read(a[:,0]-a[:,1],k)
        err=max(rms(w[[0,1,3]]-w[2]))
        rows.append([k or 'Y',*rms(w),err,classify(rms(w[2]),err)])
    write('midpoint.csv','map rms2000_ns rms1000_ns rms500_ns ref_ns control_ns status',rows)
    print(rows)
