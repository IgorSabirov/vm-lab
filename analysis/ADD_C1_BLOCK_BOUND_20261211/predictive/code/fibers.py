from explore import *
# Additional exploratory searches after the directional test
from numpy.linalg import norm, pinv, solve
def inside(x):
    assert ((x>[7,9,9,9,7,7,7])&(x<[9,17,17,17,9,9,9])).all()
def check(x,k,stem):
    inside(x)
    if k==7:assert np.array_equal(sort(x),x)
    r=np.array([integrate(x,cap,lib) for cap in [.0008,.0004,.0002]])
    np.savez_compressed(out/(stem+'.npz'),points=x,series=r)
    rows=[]
    for a in [6,7,0]:
        d=read(r[:,::2]-r[:,1::2],a)
        for i in range(d.shape[1]):
            z=rms(d[-1,i]);b=max(rms(d[0,i]-d[-1,i]),rms(d[1,i]-d[-1,i]))
            rows.append([i,a or 'Y',norm(x[2*i]-x[2*i+1]),*rms(d[:,i]),b,classify(z,b)])
    write(stem+'.csv','pair map sep rms800_ns rms400_ns rms200_ns control_ns status',rows)
    print(stem,rows,flush=True)
def six():
    x=X[:4]
    v=np.array([null(partial(i)) for i in range(4)])
    a=pinv(np.array([partial(i) for i in range(4)]))
    y0=integrate(x,.0004,lib,8)
    pair=(x[:,None,:]+np.array([.001,-.001])[None,:,None]*v[:,None,:]).reshape(-1,7)
    rows=[]
    for it in range(5):
        e=read(integrate(pair,.0004,lib,8)-y0.repeat(2,axis=0),6)
        rows.append([it,*rms(e)])
        if it<4:pair-=np.einsum('ijk,ik->ij',a.repeat(2,axis=0),e)
    write('six_search.csv','step plus0 minus0 plus1 minus1 plus2 minus2 plus3 minus3',rows)
    check(pair,6,'six')
def seven():
    data=np.load(out/'orientation.npz')
    left,right=data['x'][[0,3]]
    b=right-left
    a0,a1=0.,1.
    rows=[]
    for i in range(11):
        t=(a0+a1)/2
        A=df((left+t*b)[None,:])[0]
        sign=np.linalg.slogdet(A)[0]
        rows.append([t,sign,vals(A)[-1]])
        if sign<0:a0=t
        else:a1=t
    write('bisect.csv','t sign smin',rows)
    v=null(A)
    rows=[]
    for i in range(6):
        s=.018
        x=left+t*b+s*np.array([v,-v])
        assert np.array_equal(x,sort(x));inside(x)
        z=integrate(x,.0004,lib,8)
        e=read(z[0]-z[1],7)
        D1,D2=df(x,h=.00025,cap=.0008)
        H=np.vstack((np.column_stack(((D1-D2)@b,s*(D1+D2))),np.r_[0,v]))
        rows.append([i,t,*v,rms(e),*np.linalg.slogdet([D1,D2])[0],vals(D1)[-1],vals(D2)[-1]])
        print('search',rows[-1],flush=True)
        if i<5:
            step=solve(H,np.r_[e,(v@v-1)/2])
            t-=step[0];v-=step[1:]
    write('seven_search.csv','step t v0 v1 v2 v3 v4 v5 v6 residual_ns sign1 sign2 smin1 smin2',rows)
    check(x,7,'seven')
    D=df(x)
    E=df(x,h=.0005,cap=.0004)
    print('stability',vals(D),vals(E-D))
    np.savez_compressed(out/'orientation_pair.npz',D=D,E=E)
six()
seven()
