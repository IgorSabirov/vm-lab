import numpy as np,csv,pathlib
from scipy.spatial.distance import cdist
from collections import defaultdict
phi=np.arange(720)*(2*np.pi/720);harm=np.exp(3j*phi)
def axis(n):
    a=np.eye(3)[np.argmin(abs(n))]
    a=a-(a@n)*n;a=a/np.linalg.norm(a)
    return np.array([a,np.cross(n,a),n]).T
def observed(q):
    q=q-q[np.linalg.norm(q-q.mean(0),axis=1).argmin()]
    k=np.argsort(q[:,2]);v=q[:,0]+1j*q[:,1]
    return np.array([np.mean(np.exp(3j*np.angle(v[i])))for i in (k[-3:],k[:3])])
def energy(d):
    c=2.30
    return np.where(d<c,4*(d**-12-d**-6-c**-12+c**-6)-(d-c)*24*(c**-7-2*c**-13),0)
def probe(x,a):
    for s in (1,-1):
        y=np.stack([np.cos(phi),np.sin(phi),np.ones_like(phi)*s*np.sqrt(2)],axis=1)*a/np.sqrt(3)
        E=energy(cdist(y,x))
        z=x[:,2]*s
        out=[]
        for mask in (z>-1e30,z<=.45,z>.45):
            U=E[:,mask].sum(1)
            w=np.exp(-(U-U.min())/.055)
            out.append(np.sum(harm*w)/w.sum())
        yield out
def sign(v):return int(np.sign(v)) if abs(v)>.01 else 0
def main():
    rows=[];a0=np.load('out/validation.npz')
    for key in sorted(a0.files):
        tag,b,j=key.split('_');j=int(j)
        w=np.load('validation/'+tag+'.npz');B=axis(w['n'])
        X=w['x'];m=np.linalg.norm(X[0],axis=1)>1.35
        t=observed(X[0,~m]@B);f=a0[key]
        for g in [1,3]:
            x=X[j,m] if g==1 else f[1,:-13]-f[1,:-13].mean(0)
            actual=observed(f[g-1,-13:]@B)
            for a in (1.1,1.05,1.15):
                for mode,h in zip(['full','without','only'],np.array(list(probe(x@B,a))).T):
                    val=(h*t.conjugate()).real/abs(t)
                    C=(h[0]*h[1].conjugate()).real
                    signs=[sign(d)for d in val]
                    target=[(-1)**(j&1),(-1)**(j>>1)]
                    pair=[sign(v)for v in (actual*t.conjugate()).real/abs(t)]
                    obs=int(np.sign((actual[0]*actual[1].conjugate()).real))
                    rec=dict(tag=tag,b=b,j=j,g=g,a=a,mode=mode,top=val[0],bottom=val[1],C=C,atop=abs(h[0]),abottom=abs(h[1]),class_obs=obs,
                    defined=int(min(abs(h))>=.01),predict=int(sign(C)==obs),both_obs=int(signs==pair and 0 not in signs),both_input=int(signs==target),
                    parity=int(sign(C)==target[0]*target[1]))
                    rows.append(rec)
    with open('out/field.csv','w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    d=defaultdict(list)
    for r in rows:d[r['g'],r['a'],r['mode']].append(r)
    for k,t in sorted(d.items()):print(*k,len(t),*[sum(r[u]for r in t) for u in ['defined','predict','both_obs','both_input','parity']])
if __name__=='__main__':main()
