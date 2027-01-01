from common import *
lib=init()
dirs=[];rows=[]
for i in range(4):
    v=null(partial(i));dirs.append(v)
    u=v.copy()
    for r in [slice(1,4),slice(4,7)]:u[r]=v[r].mean()
    ky=(Y[i,-1,0,:,8:24,0]-Y[i,-1,1,:,8:24,0]).T/(2*steps[-1])
    rows.append([i,*v,np.linalg.norm(u),np.linalg.norm(v-null(partial(i,-2))),np.linalg.norm(v-null(project(6)@j(control[i],steps[-1]))),rms(ky@v)])
write('directions.csv','row v0 v1 v2 v3 v4 v5 v6 outside_splits delta_v_doubled delta_v_control DYv_rms_ns_per_rad_s',rows)
v=np.array(dirs+[[0,1,-1,0,0,0,0],np.array([0,1,1,-2,0,0,0])/np.sqrt(6)])
eps=.008*2.**-np.arange(9)
pts=np.vstack([X,X[-1]])[:,None,:]+v[:,None,:]*np.r_[0,np.outer(eps,[1,-1]).ravel()][None,:,None]
series=np.array([integrate(pts.reshape(-1,7),cap,lib) for cap in [.0008,.0004]]).reshape(2,len(v),-1,25,2)
np.savez_compressed(out/'two_sided.npz',eps=eps,directions=v,points=pts,period_speed=series)
rows=[]
for i in range(len(v)):
    for k in [0,6,7]:
        z=read(series[:,i,1:]-series[:,i,:1],k)
        for name,cx in [('signs',z[:,::2]-z[:,1::2]),('center',(z[:,::2]+z[:,1::2])/2)]:
            last=None
            for h,d,e in zip(eps,rms(cx[1]),rms(cx[0]-cx[1])):
                status=classify(d,e)
                power=np.log2(last/d) if last and status=='different' else ''
                rows.append([i,k or 'Y',name,h,d,e,status,power])
                last=d if status=='different' else None
write('two_sided.csv','row read contrast eps rms_ns control_ns status power',rows)
