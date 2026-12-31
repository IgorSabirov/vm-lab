from experiment import fit,reg,largest,ids,np,Path,savecsv,ProcessPoolExecutor,sys
sys.path.insert(0,'../renewal')
from layers import choose,candidates,align
def compute(p):
    root,b,j=p.stem.split('_')
    w=np.load('inputs/L'+root+'.npz');m=len(w['ix']);n=w['n']
    a=w['x'][0];q,T=choose(candidates(a),m=3)
    I=np.argmin(np.linalg.norm(a[q],axis=1))
    assert np.linalg.norm(a[q[I]])<.3 and abs(T[I,2]@n)>.96
    with np.load(p) as f:
        x=f['x'];y=x[-1];z=y[m:];f=f['F'][-1]
    R,d,_=fit(x[0,:m],y[:m]);H,l,_=reg(z,f,largest(z));pos=f@H@R+l@R+d
    q,A=choose(candidates(pos),m=3)
    sign=align(np.broadcast_to(T[I],A.shape),A,1)
    opposite=align(np.broadcast_to(T[I],A.shape),A,-1)
    ht=pos[q]@n
    good=np.abs(A[:,2]@n)>=np.cos(np.deg2rad(12))
    inplane=good&(np.abs(ht)<=.55)
    return dict(series=p.parent.name,root=root,b=b,j=j,full=len(q),plane=inplane.sum(),event=int(inplane.sum()>=3),same=np.sum(sign&inplane),opposite=np.sum(opposite&inplane),minus=np.sum(good&(abs(ht+1.8)<=.55)),plus=np.sum(good&(abs(ht-1.8)<=.55)),pids=ids(q[inplane]))
if __name__=='__main__':
    for s in sys.argv[1:]:
        files=sorted(Path('state',s).glob('*.npz'))
        with ProcessPoolExecutor(2) as pool:
            rows=[]
            for i,r in enumerate(pool.map(compute,files)):
                rows.append(r)
                if i%16==15:print(s,i+1,flush=True)
        savecsv('results/five_'+s+'.csv',rows)
