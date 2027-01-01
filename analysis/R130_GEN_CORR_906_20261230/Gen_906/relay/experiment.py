"""Independent occupation-basis implementation of closed pair and noise controls."""
import sys, json, csv, itertools, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import expm, eigvalsh
from scipy.sparse.linalg import expm_multiply

dest=Path(sys.argv[1])
np.set_printoptions(precision=12)
T=1.25
d=.2
eps=2e-11
basis=[(x,y,z) for x,y,z in itertools.product(range(2),range(2),range(3)) if x+y+z<=2]
occ=np.array(basis)
tot=occ.sum(axis=1)
m=len(basis)
idA=basis.index((1,0,0)); idB=basis.index((0,1,0)); id0=basis.index((0,0,0))
signed=[]
def compare(name,value,reference,atol=eps):
    value=float(value); reference=float(reference)
    err=abs(value-reference)
    signed.append((name,value,reference,err,err/abs(reference) if reference else '',atol,'OK' if err<atol else 'FAIL'))
    assert err<atol,(name,value,reference)
def table(name,fields,rows):
    with (dest/name).open('w') as f:
        w=csv.writer(f); w.writerow(fields.split()); w.writerows(rows)
def checkold(fileA,fileB):
    orig=json.loads(Path(fileA).read_text())
    other=json.loads(Path(fileB).read_text())
    def compareall(a,b,key):
        if isinstance(a,dict):
            for x in a:compareall(a[x],b[x],key+'.'+x)
        elif isinstance(a,list):
            for i,x in enumerate(a):compareall(x,b[i],key+'.'+str(i))
        else:compare(key,b,a)
    if 'clocks.json' in str(fileA):
        compare('first root',other['first_and_later_population_matches'][0]['time'],orig['first_and_later_population_matches'][0]['time'])
    else:compareall(orig,other,'information')
    return orig
old=checkold('input/information/results.json',dest/'input/information/results.json')
checkold('input/quantum/clocks.json',dest/'input/quantum/clocks.json')
def H(det=d,g=1.):
    a=np.diag((occ[:,0]-occ[:,1])*float(det))
    for i,(x,y,z) in enumerate(basis):
        for j in range(2):
            if basis[i][j]:
                u=[x,y,z+1];u[j]=0;k=basis.index(tuple(u))
                a[k,i]=a[i,k]=g*np.sqrt(z+1)
    assert np.max(abs(a*(tot[:,None]-tot)))==0
    return a
def L(s,D,noise,det=d,g=1.):
    h=H(det,g)
    # C-order vectorization. Operators use the original dimensionless time.
    q=tot[:,None] if noise=='common' else occ
    rate=np.sum((q[:,None,:]-q[None,:,:])**2,axis=2)
    return -1j*s*(np.kron(h,np.eye(m))-np.kron(np.eye(m),h.T))-D*np.diag(rate.ravel())
def seed(theta):
    v=.5*np.exp(-1j*theta*occ[:,0])*(occ[:,2]==0)
    return np.outer(v,v.conjugate()).ravel()
def B(r):
    out=np.zeros((2,2),complex)
    for i,(x,y,z) in enumerate(basis):
        for j,(X,Y,Z) in enumerate(basis):
            if x==X and z==Z:out[y,Y]+=r[i,j]
    return out
def product(rho):
    a=np.zeros((m,m),complex)
    a[np.ix_([id0,idA],[id0,idA])]=rho
    return a.ravel()
def diff(a,b):
    return np.sum(abs(eigvalsh(b-a)))/2
def transfer(s,D,noise,det=-d,g=1.,t=T):
    mat=expm(L(s,D,noise,det,g)*t)
    one=mat[:,idA*m+idA].reshape(m,m)
    p=B(one)[1,1].real
    stay=(np.diag(one).real@occ)[0]
    amp=mat[idB*m+id0,idA*m+id0]
    formula=np.exp(-D*t)*(np.cos(np.sqrt(2+det**2)*t)-1)/(2+det**2) if g else 0
    assert abs(amp-formula)<eps and abs(amp)**2<=p+eps and p+stay<=1+eps
    if noise=='common' or not D: assert abs(p-(formula*np.exp(D*t))**2)<eps
    return mat,p,amp.real,stay
compare('resonant transfer',transfer(1,0,'local',0.,1.,np.pi/np.sqrt(2))[1],1.)
compare('max transfer',transfer(-1,0,'local',-d,1.,np.pi/np.sqrt(2+d*d))[1],(50/51)**2)
compare('no transfer',transfer(1,0,'local',g=0.)[1],0)
timeline=[]; relay=[]; data=[]; clips={}
for s,noise,D in itertools.product([1,-1],['local','common'],[0.,1/32,1/8,1/2,2.]):
    W=np.column_stack([seed(th+bias) for bias in (0,np.pi) for th in (-np.pi/6,np.pi/6)])
    l=L(s,D,noise)
    result=expm_multiply(l,W,start=0,stop=12,num=241)
    compare(f'grid {s} {noise} {D}',np.max(abs(result[25]-expm(T*l)@W)),0.)
    for j,Y in enumerate(result):
        mat=Y.T.reshape(4,m,m)
        assert np.max(abs(np.trace(mat,axis1=1,axis2=2)-1))<1e-10
        assert np.max(abs(np.diagonal(mat,axis1=1,axis2=2)@tot-1))<1e-10
        r=[B(x) for x in mat]
        a,b,c,e=[x[1,1].real for x in r]
        assert abs(b-a+e-c)<eps
        timeline.append((s,noise,D,j/20,a,b,b-a,diff(*r[:2]),e-c))
        if j!=25:continue
        clips[s,noise,D]=r
        if D==0:
            for k,x in enumerate([a,b]):compare(f'indep {s} {noise} {k}',x,old['quantum_pair']['pB_negative_positive'][k if s>0 else 1-k])
        for j2,protocol in enumerate(['same','clean']):
            Dnext=D if j2==0 else 0.
            U,p,amp,stay=transfer(s,Dnext,noise)
            V,p2,amp2,_=transfer(s,Dnext,noise,d)
            assert abs(p2-p)<eps and abs(amp2-amp)<eps
            x,y=r[:2]
            data.append((s,noise,D,protocol,a,b,b-a,e-c,diff(x,y),amp,p,stay,1-stay-p,p/(1-stay)))
            for n in range(33):
                pa,pb=x[1,1].real,y[1,1].real
                pd=pb-pa; cd=abs(y[1,0]-x[1,0])
                relay.append((s,noise,D,protocol,n,pa,pb,pd,cd,diff(x,y)))
                assert abs(pd-(b-a)*p**n)<eps and abs(cd-abs(r[1][1,0]-r[0][1,0])*abs(amp)**n)<eps
                Z=U if n%2==0 else V
                x,y=[B((Z@product(z)).reshape(m,m)) for z in (x,y)]
        if D==0:
            # Return full input. Tracing out a subsystem is not time reversal.
            compare(f'reverse {s} {noise}',np.max(abs(expm(-T*l)@Y-W)),0.)
            compare(f'blocked {s} {noise}',diff(*[B((expm(T*L(s,0,noise,g=0))@v).reshape(m,m)) for v in W.T[:2]]),0.)
        else:
            for k in (0,1):
                if noise=='common':assert abs(r[k][1,1]-clips[s,noise,0.][k][1,1])<eps
for (s,noise,D),r in clips.items():
    for i in range(2):assert np.max(abs(r[i].conj()-clips[-s,noise,D][1-i]))<eps
table('summary.csv','sign noise D protocol pB_neg pB_pos contrast inverted_contrast distance_B amp p_transfer p_stay p_bus repeated_sink_bound',data)
table('timeline.csv','sign noise D t_abs pB_neg pB_pos contrast distance_B inverted_contrast',timeline)
table('relay.csv','sign noise D protocol n p_neg p_pos contrast offdiag_diff trace_distance',relay)
table('comparison.csv','check value reference abs_error rel_error tolerance status',signed)
(dest/'versions.json').write_text(json.dumps(dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),indent=2)+'\n')
print('PASS',len(signed),'checks,',len(timeline),'timeline rows,',len(relay),'relay rows.')
