from switch import *
from metrics import group
def phases(x,n):
    d=x-x[np.linalg.norm(x-x.mean(0),axis=1).argmin()]
    a=np.eye(3)[abs(n).argmin()];a-=n*(n@a);a/=np.linalg.norm(a)
    b=np.cross(n,a)
    v=d@a+1j*(d@b)
    si=np.argsort(d@n)
    return np.array([np.mean(np.exp(3j*np.angle(v[ids]))) for ids in (si[-3:],si[:3])])
def target(tag):
    w=np.load('../contact/inputs/'+tag+'.npz')
    x=w['x'][0];n=w['n']
    return phases(x[np.linalg.norm(x,axis=1)<=1.35],n),n
def row(tag,b,j,g,y,t,n):
    z=phases(y,n)
    c=float((z[0]*z[1].conjugate()).real)
    p=(z*t.conjugate()).real/abs(t)
    u,v=(1 if j&1==0 else -1),(1 if j&2==0 else -1)
    return dict(tag=tag,b=b,j=j,g=g,C=c,top=p[0],bottom=p[1],top_abs=abs(z[0]),bottom_abs=abs(z[1]),upper=int(u*p[0]>0),lower=int(v*p[1]>0),correct=int(u*v*c>0),both=int(u*p[0]>0 and v*p[1]>0))
def analyze(rr):
    for k,z in sorted(group(rr,'g').items()):
        A=list(group(z,'tag','b').values())
        print(k,len(z),'upper lower parity both exact4(parity) exact4(both)',*[sum(r[m]for r in z)for m in ['upper','lower','correct','both']],*[sum(all(r[m] for r in a)for a in A)for m in ['correct','both']])
        print('j=0..3',[[round(float(np.mean([r[m]for r in h])),4) for m in ['C','top','bottom']]for i,h in sorted(group(z,'j').items())])
if __name__=='__main__':
    rr=[];data=np.load('out/two.npz')
    for tag in ROOTS:
        t,n=target(tag)
        for b in range(4):
            for j in range(4):
                rr.append(row(tag,b,j,0,gas0(tag,b),t,n))
                for g in (1,2,3):
                    z=data[f'{tag}_{b}_{j}_stage{g}'][-1,66:]
                    rr.append(row(tag,b,j,g,z,t,n))
    write('triangles',rr);analyze(rr)
