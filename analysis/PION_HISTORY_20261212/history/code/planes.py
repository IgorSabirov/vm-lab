from pathlib import Path
import math,sys,csv,json
import numpy as np
from physics import produce
from concurrent.futures import ProcessPoolExecutor
out=Path(sys.argv[1])
pions=json.loads((out/'history.json').read_text())['inputs']
def second(R,n,mode,pin):
    # Independent sampler by positive monomial mixture for (.9+.3 z²)².
    if mode=='iso':z=R.uniform(-1,1,n)
    else:
        power=R.choice([1,3,5],size=n,p=np.array([.81,.18,.018])/1.008)
        z=R.random(n)**(1/power)*R.choice([-1,1],size=n)
    psi=R.uniform(0,2*np.pi,n)
    s=np.sqrt(1-z*z);co=np.cos(psi);si=np.sin(psi)
    u=np.stack([s*co,s*si,z],axis=1)
    w=np.stack([-si,co,np.zeros(n)],axis=1)
    v=np.cross(w,u)
    M=134.9768;E=pin[0,0];q=np.sqrt(E*E-M*M)
    k=np.empty((n,4,4));az=R.uniform(0,2*np.pi,(n,2))
    for j in range(2):
        c=R.uniform(-1,1,n)
        t=(v*np.cos(az[:,j,None])+w*np.sin(az[:,j,None]))*(M*np.sqrt(1-c*c))[:,None]
        axis=u*(-1)**j
        for sign,i in [(1,2*j),(-1,2*j+1)]:
            k[:,i,0]=(E+sign*q*c)/2
            k[:,i,1:]=.5*(axis*(q+sign*E*c)[:,None]+sign*t)
    k=np.take_along_axis(k,R.random((n,4)).argsort(axis=1)[:,:,None],axis=1)
    return k,np.cos(2*(az[:,0]-az[:,1]))
def unit(v):
    return v/np.linalg.norm(v,axis=1)[:,None]
def dot(a,b):
    return np.einsum('ij,ij->i',a,b)
def measure(k):
    pair=np.argmin(abs(k[:,0,0,None]+k[:,1:,0]-np.hypot(344.,139.57039)),axis=1)
    perm=np.array([[0,1,2,3],[0,2,1,3],[0,3,1,2]])[pair]
    a,b,c,d=np.take_along_axis(k,perm[:,:,None],axis=1)[:,:,1:].transpose(1,0,2)
    u=unit(a+b)
    n1,n2=unit(np.cross(a,b)),unit(np.cross(c,d))
    val1=2*dot(n1,n2)**2-1
    t1=unit(a-u*dot(a,u)[:,None]);t2=unit(c-u*dot(c,u)[:,None])
    return val1,2*dot(t1,t2)**2-1
def run(cell):
    g,j,i=cell
    algo=['original','azimuth'][g];mode=['SD','iso'][j];tag=['AB','BA'][i]
    pin=np.array(pions[tag])
    rows=[]
    for block in range(50):
        R=np.random.Generator([np.random.PCG64,np.random.Philox][g](np.random.SeedSequence([72122026,g,j,i,block])))
        n=20000
        if g==0:k,_=produce(R,n,mode,pin)
        else:k,direct=second(R,n,mode,pin)
        y,z=measure(k)
        assert np.isfinite(y).all() and np.isfinite(z).all() and len(y)==n
        err1=abs(y.mean()-z.mean())
        err2=abs(y.mean()-direct.mean()) if g else None
        assert err1<1e-9 and (err2 is None or err2<1e-9)
        rows.append([algo,mode,tag,block,n,y.sum(),y@y,err1,err2])
    return rows
if __name__=='__main__':
    cells=[(g,j,i) for g in range(2) for j in range(2) for i in range(2)]
    with ProcessPoolExecutor(max_workers=4) as pool:
        tab=dict(zip(cells,pool.map(run,cells)))
    with (out/'planes_blocks.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow('algorithm model history block n sum sum2 projection_error azimuth_error'.split())
        for rows in tab.values():w.writerows(rows)
    with (out/'planes_test.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow('algorithm model n_each mean_AB mean_BA delta se z p'.split())
        for g in range(2):
            for j in range(2):
                m=[];v=[]
                for i in range(2):
                    rows=tab[g,j,i]
                    n,t,s=np.sum([r[4:7] for r in rows],axis=0)
                    assert n==1e6
                    m.append(t/n);v.append((s-t*t/n)/(n-1))
                se=np.sqrt(sum(v)/n);z=(m[0]-m[1])/se
                w.writerow([*rows[0][:2],int(n),*m,m[0]-m[1],se,z,math.erfc(abs(z)/np.sqrt(2))])

