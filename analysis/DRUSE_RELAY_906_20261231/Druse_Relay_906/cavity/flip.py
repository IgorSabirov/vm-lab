from certify import *
def rotate(tag,j):
    b=0;dt=.004
    X,n=init(tag);a=X[j]
    z=np.vstack([a,prep(a,supply(tag,b,1))[0]])
    y=run(z,random_v(z,[351906,ROOTS.index(tag),b]),dt=dt,blocks=10,save=10,alpha=0.)[0][-1]
    Q=2*np.outer(n,n)-np.eye(3)
    data=[];states={}
    for k in (0,1):
        q=y[66:]-y[66:].mean(0)
        if k:q=q@Q
        for g in [2,3]:
            p=supply(tag,b,g)
            fresh,ok=prep(q,p,g==2)
            z=np.vstack([fresh,q]) if g==2 else np.vstack([q,fresh])
            v=random_v(z,[354906+g,ROOTS.index(tag),b])
            f=run(z,v,dt=dt,blocks=10,save=10,alpha=0.)[0][-1]
            r=assess(tag,j,g,f)
            data.append(dict(tag=tag,j=j,g=g,turn=k,valid=int(ok),distance=np.linalg.norm(f[r['center']]-f[66:].mean(0)),**r))
            states[f'{tag}_{j}_{k}_{g}']=f
            q=f[:66]-f[:66].mean(0)
    return data,states
if __name__=='__main__':
    data=[];states={}
    for tag in ROOTS:
        for j in [0,3]:
            d,u=rotate(tag,j);data.extend(d);states.update(u)
            print(tag,j,len(data),flush=True)
        write('flip',data)
        np.savez_compressed(OUT/'flip.npz',**states)
