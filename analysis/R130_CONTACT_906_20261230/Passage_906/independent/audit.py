"""Independent negative evolution with colour ports, NumPy and C++17. No LAMMPS."""
from pathlib import Path
import csv, ctypes, itertools, subprocess, tempfile
import numpy as np
HERE=Path(__file__).resolve().parent
RC=2.3
A=4**(1/3);L=4*A
def delta(d):return d-L*np.rint(d/L)
def initial():
    # Reproduce the archived construction and generator order locally.
    basis=np.array([[0.,0,0],[0,.5,.5],[.5,0,.5],[.5,.5,0]])
    cells=np.array(list(itertools.product(range(4),repeat=3)))
    x=A*((cells[:,None,:]+basis).reshape(-1,3)+.1)
    core=np.linalg.norm(x-x[168],axis=1)<.8*A
    assert sum(core)==13
    r=x[168].copy()
    x[168]=r-[.27*A,0,0]
    x[171]=r+[.27*A,0,0]
    twice=2*(1.5*255*.06)
    v=np.random.default_rng(90816).standard_normal((256,3))
    v-=v.mean(axis=0)
    v*=np.sqrt(twice/np.sum(v*v))
    c=np.zeros_like(v);c[core]=v[core]-v[core].mean(0)
    v=(v-c)*np.sqrt(twice*.495/np.sum((v-c)**2))+c*np.sqrt(twice*.505/np.sum(c*c))
    return x,v


def parse(w):
    ia=ib=0;out=[]
    for m in map(lambda c:int(c,16),w):
        a=(m&1)+2*((m>>2)&1);b=((m>>1)&1)+2*((m>>3)&1)
        out.append((4*ia+a if a else 0,4*ib+b if b else 0))
        ia+=bool(a);ib+=bool(b)
    return out


def show(z):
    k,=[i for i,(a,b) in enumerate(z) if 0<b<4]
    return ''.join('%X'%((0,1,4,5)[a%4]+(0,2,8,10)[b%4]) for a,b in z[k:]+z[:k])


def backward(z):
    # L inverse, Q inverse, I. High bits carry each nonempty port's name.
    t=[]
    for a,b in z:
        perm=(0,3,1,2) if a and b else (0,2,1,3)
        t.append((a-a%4+perm[a%4],b-b%4+perm[b%4]))
    z=[(t[k-1][0],b) for k,(_,b) in enumerate(t)]
    c=[(a%4,b%4) for a,b in z];n=len(z)
    left={k for k in range(n) if (c[k],c[(k+1)%n]) in [((1,0),(0,1)),((0,2),(2,0))]}
    t=[]
    for k,(a,b) in enumerate(z):
        if (k-1)%n in left:continue
        if k in left:
            u,w=z[(k+1)%n];t.append((a+u,b+w))
        elif c[k]==(1,1):t.extend([(a,0),(0,b)])
        elif c[k]==(2,2):t.extend([(0,b),(a,0)])
        else:t.append((a,b))
    return t


def diagnostic(x,v):
    i,j=np.triu_indices(256,1)
    u=np.abs(delta(x[i]-x[j]));r=np.linalg.norm(u,axis=1)
    other=(i!=168)|(j!=171)
    ii=np.flatnonzero(other)
    gap=ii[np.argmin(abs(r[ii]-RC))]
    close=ii[np.argmin(r[ii])]
    # Also check margins of neighbours touching one of the two specified atoms.
    pair=np.flatnonzero(other & (np.isin(i,[168,171])|np.isin(j,[168,171])))
    q=pair[np.argmin(abs(r[pair]-RC))]
    return [i[gap],j[gap],r[gap],abs(r[gap]-RC),i[close],j[close],r[close],
            L/2-u[ii].max(),i[q],j[q],abs(r[q]-RC),int(np.sum(r[ii]<RC))]


def g(r):return 24*(2*r**-13-r**-7)


def simulate(advance,w,rate):
    z=parse(w)
    x,v=initial()
    rows=[];path=[];info=[]
    for k in range(1,17):
        before=show(z)
        d=delta(x[168]-x[171]);r=np.linalg.norm(d);e=d/r
        speed=float((v[168]-v[171])@e)
        f=g(r)-g(RC) if r<RC else 0.
        if k==13:info=[rate,w,r,speed,f,RC-r,L/2-max(abs(d)),*diagnostic(x,v)]
        j,=[j for j,(a,b) in enumerate(z) if 0<a<4]
        a,b=z[j]
        W=bool(b and a%4!=b%4);R=W and speed<0
        if R:z[j]=(a-a%4+b%4,b-b%4+a%4)
        if W:
            v[168]-=speed*e
            v[171]+=speed*e
        z=backward(z)
        trace=np.empty((rate//8+1,2))
        advance(x,v,L,-1/rate,rate//8,trace)
        assert abs(trace[0,1]-(-speed if W else speed))<1e-12
        path.append(np.vstack(([r,speed],trace)))
        rows.append([rate,w,k,-(k-1)/8,before,r,speed,f,int(W),int(R),show(z),len(z),
                     trace[:,0].min(),trace[:,0].max(),trace[:,1].min(),trace[:,1].max()])
    path12=np.vstack(path[:12])
    for a in (path12,np.vstack(path),np.vstack(path[1:12])):
        info.extend([*a.min(0),*a.max(0),np.sum(np.diff(a[:,0]<RC)!=0)])
    return rows,info


def write(file,cols,rows):
    with (HERE/file).open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(cols.split())
        for r in rows:
            assert len(r)==len(cols.split())
            w.writerow(r)


def main():
    rows=[];checks=[]
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        lib=Path(tmp)/'integrator.so'
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-ffp-contract=off','-shared','-fPIC',str(HERE/'verlet.cpp'),'-o',str(lib)],check=True)
        advance=ctypes.CDLL(str(lib)).advance
        ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
        advance.argtypes=[ptr,ptr,ctypes.c_double,ctypes.c_double,ctypes.c_int,ptr]
        advance.restype=None
        for rate in (1024,2048,4096):
            for word in ('539A0','593A0'):
                track,info=simulate(advance,word,rate)
                rows.extend(track);checks.append(info)
                print('rate, word, r, d, force, gap and other closest to cutoff:',*info[:11],flush=True)
                print('r_min, d_min, r_max, d_max and crossings up to -13:',*info[19:24],flush=True)
    write('trajectory.csv','rate word k t_read before r d signed_force W R after length r_free_min r_free_max d_free_min d_free_max',rows)
    fields='rate word r d signed_force rc_minus_r image_gap i j r_other cutoff_gap_other closest_i closest_j r_closest other_image_gap adjacent_i adjacent_j adjacent_cutoff_gap others_inside'
    for tag in ('to_read','all','from_second_to_read'):
        fields+=' '+' '.join(tag+'_'+f for f in ('r_min','d_min','r_max','d_max','crossings'))
    write('check13.csv',fields,checks)
    # Reference files are only used after the autonomous trajectories are complete.
    root=HERE.parent/'source'/'history'
    with (root/'transfer.csv').open() as f:
        ref={int(r['rate']):r for r in csv.DictReader(f) if r['w']=='539A0' and r['u']=='593A0' and r['seed']=='90816' and r['sign']=='-1'}
    with (root/'selected.csv').open() as f:
        sel={(int(r["rate"]),int(r["k"])):r for r in csv.DictReader(f) if r['w']=='539A0' and r['u']=='593A0' and r['seed']=='90816' and r['sign']=='-1'}
    assert set(ref)=={1024,2048}
    errs=[]
    for rate,w,k,_,_,r,d,force,W,R,result,*_ in rows:
        q='1' if w=='539A0' else '2'
        if rate in ref:
            assert str(W)==ref[rate]['W'+q][k-1] and str(R)==ref[rate]['R'+q][k-1]
            assert result==ref[rate]['words'+q].split('|')[k-1]
        if rate in ref and W:errs.append(abs(d-float(sel[rate,k]['test'+q])))
    print('64 reference steps verified. Maximum active radial test error (1024,2048):',max(errs))
    assert max(errs)<1e-8


if __name__=='__main__':main()
