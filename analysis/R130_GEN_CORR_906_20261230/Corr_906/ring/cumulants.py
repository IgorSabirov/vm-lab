"""Sixth-order connected moments in the full Fourier basis, exact Eisenstein coordinates."""
from pathlib import Path
from itertools import product
from math import factorial
import csv,sys,numpy as np
N=729
D=list(product(range(3),repeat=6))
def idx(t):return sum(x*3**(5-i) for i,x in enumerate(t))
def support(t):return [i for i,x in enumerate(t) if x]
def char(t):return ''.join('0pm'[x]for x in t)
def combine(a,b,c,d):return a*c-b*d, a*d+b*c-b*d
def norm(a,b):return a*a-a*b+b*b
def fft(v):
    a=v.reshape([3]*6).astype('int64');b=np.zeros_like(a)
    for i in range(6):
        p,q,r=np.moveaxis(a,i,0)
        u,v,w=np.moveaxis(b,i,0)
        a=np.stack((p+q+r,p-v+w-r,p-w+v-q),axis=i)
        b=np.stack((u+v+w,u+q-v-r,u+r-w-q),axis=i)
    return list(zip(a.ravel().tolist(),b.ravel().tolist()))
def split(t):
    where=support(t);k=len(where);n=idx(t)
    if k<=1:return []
    w=[t[i]*3**(5-i) for i in where[1:]]
    return [(n-j,j,N**(r.bit_count()-1)) for r in range(1,2**(k-1))for j in [sum(v for i,v in enumerate(w) if (r>>i)&1)]]
by=[[]for _ in range(7)]
for i,t in enumerate(D):by[len(support(t))].append(i)
meta=[(n,N**(k-1),split(D[n])) for k in range(1,7)for n in by[k]]
def cumul(F):
    out=[None]*N
    for n,scale,parts in meta:
        a,b=F[n];a*=scale;b*=scale
        for p,q,m in parts:
            c,d=out[p];e,f=F[q]
            a-=m*(c*e-d*f);b-=m*(c*f+d*e-d*f)
        out[n]=a,b
    return out
def partitions(t):
    if not t:yield [];return
    for q in partitions(t[1:]):
        yield [t[0]]+q
        for i,v in enumerate(q):yield q[:i]+[v+t[0]]+q[i+1:]
def crosscheck(hist,F,out):
    # enumerate all 203 set partitions independently; direct Fourier transform with dot products
    M=np.asarray(D)
    residual=(M@M.T)%3
    p=np.stack([(residual==v)@hist for v in (0,1,2)])
    assert list(zip((p[0]-p[2]).tolist(),(p[1]-p[2]).tolist()))==F
    for n in by[6]:
        a=b=r=0
        for blocks in partitions([v*3**(5-i) for i,v in enumerate(D[n])]):
            c,d=1,0;r+=1
            for j in blocks:c,d=combine(c,d,*F[j])
            m=len(blocks);scale=(-1)**(m-1)*factorial(m-1)*N**(6-m)
            a+=scale*c;b+=scale*d
        assert r==203 and (a,b)==out[n]
def series(src,pat,law,s):
    v=np.fromfile(src/f'{pat}_{law}_{s}.dat','<u2').reshape((729,-1,2))
    assert v.shape[1]==(258 if law=='G' else 257)
    return v
def main(src,dst):
    dst.mkdir(parents=True,exist_ok=True)
    with (dst/'spectrum.csv').open('w') as f,(dst/'moments.csv').open('w') as g,(dst/'controls.csv').open('w') as h,(dst/'colors.bin').open('wb') as u:
        a=csv.writer(f,lineterminator='\n');b=csv.writer(g,lineterminator='\n');c=csv.writer(h,lineterminator='\n')
        a.writerow('pattern sign t character M_a M_b K_a K_b'.split())
        b.writerow('pattern sign t missing nonuniform_1 nonuniform_2 nonuniform_3 nonuniform_4 nonuniform_5 nonuniform_6 connected_1 connected_2 connected_3 connected_4 connected_5 connected_6 squared_norm_K6_numerator Msum_a Msum_b Ksum_a Ksum_b Malt_a Malt_b Kalt_a Kalt_b'.split())
        c.writerow('pattern sign law snapshots nonuniform_snapshots changes_L max_L'.split())
        for pat,s in product(('7BC','46980'),(1,-1)):
            for law in ('fix','S','F'):
                v=series(src,pat,law,s)
                bad=sum(int((np.bincount(r,minlength=N)!=1).any()) for r in v[:,:,0].T)
                assert bad==0
                c.writerow((pat,s,law,len(v[0]),bad,np.count_nonzero(np.diff(v[:,:,1],axis=1)),v[:,:,1].max()))
            v=series(src,pat,'G',s)
            v.astype('<u2').tofile(u)
            first={}
            for t,col in enumerate(v[:,:257,0].T):
                hist=np.bincount(col,minlength=N)
                F=fft(hist);C=cumul(F)
                if t<=4:crosscheck(hist,F,C)
                m=[sum(F[i]!=(0,0)for i in ix)for ix in by[1:]]
                k=[sum(C[i]!=(0,0)for i in ix)for ix in by[1:]]
                r=sum(norm(*C[i]) for i in by[6])
                v1=idx((1,)*6);v2=idx((1,2)*3)
                for i in by[6]:
                    a.writerow((pat,s,t,char(D[i]),*F[i],*C[i]))
                b.writerow((pat,s,t,np.count_nonzero(hist==0),*m,*k,r,*F[v1],*C[v1],*F[v2],*C[v2]))
                for n,kd in enumerate(k,1):
                    if kd:first.setdefault(n,t)
                if t<5:print(pat,s,t,m,k,r**0.5/N**6,F[v1],C[v1],F[v2],C[v2],flush=True)
            print('first',pat,s,first,flush=True)
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
