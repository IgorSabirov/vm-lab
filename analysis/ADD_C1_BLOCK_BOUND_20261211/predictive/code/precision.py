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
    # Independent check at fixed points, no adjustment
    x=np.vstack([np.load(out/(s+'.npz'))['points'] for s in ['six','seven']])
    series=np.array([integrate(x,cap,lib) for cap in [.0008,.0004,.0002]])
    np.savez_compressed(out/'extended.npz',points=x,period_speed=series)
    rows=[]
    for k in [6,7,0]:
        v=read(series[:,::2]-series[:,1::2],k)
        for i in range(len(x)//2):
            r=rms(v[:,i]);err=max(rms(v[:-1,i]-v[-1,i]))
            rows.append([i,k or 'Y',*r,err,classify(r[-1],err)])
    write('extended.csv','pair map rms800_ns rms400_ns rms200_ns control_ns status',rows)
    z=x[-2:]
    def jac(h,cap):
        t=z[:,None,:]+np.vstack((np.eye(7),-np.eye(7)))*h
        w=integrate(t.reshape(-1,7),cap,lib,8).reshape(2,14,8,2)
        return read((w[:,:7]-w[:,7:])/(2*h),7).transpose(0,2,1)
    a,b,d=[jac(h,cap) for h,cap in [(.00025,.0008),(.000125,.0008),(.000125,.0004)]]
    np.savez_compressed(out/'extendedD.npz',a=a,b=b,d=d)
    write('extendedD.csv','point sign s7 step_delta solver_delta',[[i,int(np.linalg.slogdet(d[i])[0]),vals(d[i])[-1],vals(a[i]-b[i])[0],vals(b[i]-d[i])[0]] for i in range(2)])
