from two import *
from grains import _local
def zorient(z,n,idx):
    t,v,u=motifs(z,subset=[idx])
    out=[]
    for tr,d,M in zip(t,v,u):
        if abs(n@d)<np.cos(np.deg2rad(12)):continue
        out.append((tr if n@d>=0 else tr[[0,2,1]],M if n@d>=0 else M[::-1],np.rad2deg(np.arccos(np.clip(abs(n@d),0,1)))))
    return out
def assess(tag,j,g,y):
    w=np.load('../contact/inputs/'+tag+'.npz')
    x=w['x'][j];n=w['n'];ii=np.argmin(np.linalg.norm(x,axis=1))
    A=zorient(x,n,ii)
    c=66+np.linalg.norm(y[66:]-y[66:].mean(0),axis=1).argmin()
    u=cKDTree(y);ix=u.query(y[c],13)[1][1:];cl=_local(y,u,.15,1.35)[0][c]
    B=[b for b in zorient(y,n,c) if min(b[0])>=66]
    same=swap=np.inf;win=None
    for tr,V,theta in B:
        for orig,U,_ in A:
            d=max(angle(U,V));s=max(angle(U,V[::-1]))
            if d<same:same=d;win=(tr,theta,orig)
            swap=min(swap,s)
    bs=sum(ix>=66);D=int(bs==12 and same<=12)
    return dict(center=c,cn=bs,label=cl,same=same,swap=swap,strict=D,
      triples=len(B),best=ids(win[0]) if win else '',ang=win[1] if win else np.nan,orig=ids(win[2]) if win else '')
def direct(y,v,dt):
    x=y.copy();u=v.copy()
    k,l=np.triu_indices(len(x),1)
    def acceleration(y):
        z=y[k]-y[l];r=np.linalg.norm(z,axis=1)
        use=r<2.3;r=r[use]
        G=(48*r**-13-24*r**-7+24*(2.3**-7-2*2.3**-13))/r
        a=np.zeros_like(y)
        h=z[use]*G[:,None]
        np.add.at(a,k[use],h);np.add.at(a,l[use],-h)
        return a
    a=acceleration(x)
    for i in range(round(2.4/dt)):
        x=x+u*dt+a*(dt*dt/2)
        b=acceleration(x);u+=(b+a)*dt/2;a=b
    return x
def isolated(q,tag,b,g,dt):
    a=q-q.mean(0)
    p=supply(tag,b,g)
    new,ok=prep(a,p,g==2)
    z=np.vstack([new,a]) if g==2 else np.vstack([a,new])
    v=random_v(z,[354906+g,ROOTS.index(tag),b])
    return run(z,v,dt=dt,blocks=10,save=10,alpha=0.)[0][-1]
def witness():
    tag='0m';b=0
    allr=[];orientation=[];runcheck=[];traces={}
    for dt in (.004,.002,.001):
        for j in range(4):
            print(tag,b,j,dt,flush=True)
            rr,D=one(tag,b,j,dt)
            allr+=rr
            for g in (1,2,3):
                F=D['stage'+str(g)];traces[f'dt{dt}_j{j}_g{g}']=F
                for k in (0,8,9,10):
                    orientation.append(dict(dt=dt,j=j,g=g,frame=k,**assess(tag,j,g,F[k])))
                if j==3 and g>1:
                    last=D['stage'+str(g-1)][-1]
                    a=last[66:] if g==2 else last[:66]
                    iso=isolated(a,tag,b,g,dt)
                    err=np.max(abs(iso-F[-1]))
                    delta=np.nan
                    if g==3 and dt==.004:
                        delta=np.max(abs(direct(F[0],random_v(F[0],[354906+g,ROOTS.index(tag),b]),dt)-F[-1]))
                    runcheck.append(dict(dt=dt,j=j,g=g,isolation=err,independent=delta))
        write('witness',allr);write('direction',orientation);write('dynamics',runcheck)
        np.savez_compressed('out/witness.npz',**traces)
def full():
    data=np.load('out/two.npz')
    rr=[]
    for key in sorted(data.files):
        tag,b,j,g=key.split('_');g=int(g[-1]);b=int(b);j=int(j)
        rr.append(dict(tag=tag,b=b,j=j,g=g,**assess(tag,j,g,data[key][-1])))
    assert len(rr)==384
    write('direction_all',rr)
if __name__=='__main__':
    if sys.argv[1:] and sys.argv[1]=='full':full()
    else:witness()
