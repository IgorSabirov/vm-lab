"""Run from the package directory. Node code = founder index + sign + daughter ranks."""
from engine import *
from pathlib import Path
import sys,json,hashlib
ROOT=Path(__file__).resolve().parent.parent
axis=np.array([1.,.2,.1]);axis/=np.linalg.norm(axis)
dt=.004
def kick(x,u=axis,a=2.15):
    return dz(a*np.tanh((dz(x)@u)[:,None]/.65)*u)
def bath(y,tag,sgn):
    rs=9061230+int(tag[0])*1000000+int('1'+tag[2:])
    rng=np.random.default_rng(rs)
    n=1672-len(y)
    assert n>=0
    if n==0:return np.empty((0,3)),np.empty((0,3)),rs
    z=rng.uniform(-10.5,10.5,(30000,3))
    z=z[np.linalg.norm(z,axis=1)<10.5]
    z=z[cKDTree(y).query(z)[0]>1.14]
    nb=cKDTree(z).query_ball_tree(cKDTree(z),1.04)
    good=np.ones(len(z),bool);ids=[]
    for j in range(len(z)):
        if good[j]:
            ids.append(j);good[nb[j]]=False
            if len(ids)==n:break
    assert len(ids)==n
    g=z[ids];w=rng.normal(size=g.shape)
    return g,sgn*(vtemp(g,w,.25) if n>=4 else w*.5),rs
def growth(gx,gv,step=dt):
    m=MD(gx,gv,step);ss=round(.24/step)
    fac=[];thermo=[]
    for a,t in [(.62,.222)]*250+[(.6,.055)]*25:
        m.run(ss);u=m.get('v');e=m.E()
        f=np.sqrt(1+a*(t/T(u)-1))
        w=u.mean(0)+(u-u.mean(0))*f;m.set('v',w)
        fac.append(f);thermo.append([T(u),t,e,.5*((w*w).sum()-(u*u).sum())])
    x,v=m.get('x'),m.get('v');m.close()
    return x,v,np.array(fac),np.array(thermo)
def strike(x,v,dv,step=dt):
    m=MD(x,v+dv,step);e=m.E()
    m.run(round(9.6/step)); bx,bv=m.get('x'),m.get('v');ee=m.E()
    m.close()
    return bx,bv,np.array([e,ee])
def file(tag):return ROOT/'data'/tag/'run.npz'
def run(tag):
    start=time.monotonic();dest=file(tag)
    if dest.is_file():
        with np.load(dest) as d:return d['sizes'].tolist()
    dest.parent.mkdir(exist_ok=True,parents=True)
    sgn=1 if tag[1]=='p' else -1
    if len(tag)==2:
        d=np.load(ROOT/'input'/f'p{tag[0]}m_vac.npz')
        idx=comps(d['x'][-1])[0];x=d['x'][-1,idx];v=sgn*d['v'][-1,idx]
        extra=dict(keep=idx)
    else:
        with np.load(file(tag[:-1])) as d:
            ix=comps(d['bx'],2.3)[int(tag[-1])]
            assert len(ix)>=40
            y=dz(d['bx'][ix]);w=dz(d['bv'][ix])
        gas,vv,rs=bath(y,tag,sgn)
        gx=np.vstack([y,gas]);gv=np.vstack([w,vv])
        fx,fv,fac,thermo=growth(gx,gv)
        idx=comps(fx)[0]
        x=fx[idx];v=fv[idx]
        extra=dict(keep=idx,ix=ix,gx=gx,gv=gv,fx=fx,fv=fv,fac=fac,thermo=thermo,seed=rs)
    dv=kick(x);bx,bv,ener=strike(x,v,dv)
    sizes=list(map(len,comps(bx,2.3)))
    np.savez(dest.parent/'temp.npz',x=x,v=v,bx=bx,bv=bv,dv=dv,sizes=sizes,ener=ener,**extra)
    (dest.parent/'temp.npz').replace(dest)
    print(tag,len(x),sizes[:5],round(time.monotonic()-start,2),flush=True)
    return sizes
def tree(tag):
    sizes=run(tag)
    if len(tag)<5:
        for j,n in enumerate(sizes):
            if n>=40:
                assert j<10
                tree(tag+str(j))
if __name__=='__main__':
    if sys.argv[1]=='one':run(sys.argv[2])
    else:tree(sys.argv[1])
