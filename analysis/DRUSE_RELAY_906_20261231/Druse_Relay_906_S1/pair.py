from fixed import *
from experiment import run,look
from collections import Counter
def classify(y,R,d,n,B,old=None):
    pos=y@R+d
    *_,ii,nn=look(y)
    sel=ii[(abs(nn@R@n)>=np.cos(np.deg2rad(12)))&(abs(pos[ii]@n)<=.55)]
    z=pos@n
    # All trial sites around a tested center are within 1.91 plus .45 of it.
    sub=np.where(abs(z)<=3.1)[0]
    q,A=choose(candidates(pos[sub]),m=3)
    q=sub[q]
    keep=(abs(A[:,2]@n)>=np.cos(np.deg2rad(12)))&(abs(z[q])<=.55)
    q,A=q[keep],A[keep]
    dis,ix=cKDTree(pos).query(pos[q,None]+template@A)
    assert np.all(dis<=.27)
    full=[set(x)|{i} for x,i in zip(ix,q)]
    assert all(len(p)==19 for p in full)
    avail=set().union(*full)
    if old is None:old=(set(sel),set(q),avail)
    V=np.broadcast_to(B,A.shape)
    return dict(Y=len(sel),Yids=ids(sorted(sel)),cb=len(q),cbids=ids(q),members=ids(sorted(avail)),direct=align(V,A,1).sum(),opposite=align(V,A,-1).sum(),
        newY=len(set(sel)-old[0]),newCB=len(set(q)-old[1]),disjoint=sum(not (p&old[2])for p in full),disjoint_ids=ids([i for i,p in zip(q,full) if not p&old[2]])),(set(sel),set(q),avail)
def evaluate(arg):
    s,path=arg
    t,b,j=path.stem.split('_')
    B,n,m=ref(t)
    with np.load(path) as w:
        a=w['x'];v=w['v'][m:];z=a[-1,m:];plus=w['F'][-1]
        R,d,_=fit(a[0,:m],a[-1,:m])
    dt=.004 if s=='large' else .002
    params=dict(dt=dt,blocks=25,warm=0,alpha=0.,save=5)
    F,V,th=run(z,-v,**params)
    assert np.array_equal(F[0],z)
    ex=ev=''
    if t=='0m' and b=='0':
        back,bv,_=run(F[-1],-V[-1],**params)
        ex=np.max(abs(back[-1]-z));ev=np.max(abs(bv[-1]-v))
    np.savez_compressed(Path('state/paired')/(s+'_'+path.name),F=F,U=V[-1],post=th)
    data=read(path.with_suffix('.csv'))
    c=largest(z);rows=[];old=None
    for sign,f in [('cut',z),('plus',plus),('minus',F[-1])]:
        H,h,_=reg(z,f,c)
        r,p=classify(f,H@R,h@R+d,n,B,old)
        if sign=='cut':old=p
        if sign!='minus':assert r['Yids']==data[1 if sign=='cut' else -1]['pids']
        rows.append(dict(series=s,root=t,b=b,j=j,sign=sign,drift=max(abs(th[:,5]-th[0,4]))/len(z),echo_x=ex,echo_v=ev,**r))
    return rows
if __name__=='__main__':
    Path('state/paired').mkdir(parents=True,exist_ok=True)
    for s in sys.argv[1:]:
        files=sorted(Path('state',s).glob('*.npz'))
        assert len(files)==dict(large=128,largeH=32,S1=96)[s]
        with ProcessPoolExecutor(6) as pool:
            rows=[]
            for i,r in enumerate(pool.map(evaluate,[(s,p) for p in files])):
                rows+=r
                if i%16==15:
                    print(s,i+1,flush=True);savecsv('results/paired_'+s+'.csv',rows)
