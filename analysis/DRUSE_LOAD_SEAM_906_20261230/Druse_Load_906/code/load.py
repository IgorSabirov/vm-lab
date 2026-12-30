from run import *
from probe import scale
from pathlib import Path
import csv
def path(tag):return ROOT/'cases'/(tag+'.npz')
def arr(tag):
    key,sg,level=tag.split('_')
    d=np.load(ROOT/'starts'/(key+'.npz'))
    x=d['x'];v=d['v']*(1 if sg=='p'else -1)
    step={'h':.002,'q':.001}.get(level[:1],.004)
    lev=level[1:] if step<.004 else level
    if lev[0]=='a':dv=kick(x,axis,float(lev[1:])/100)
    else:dv=scale(x,v,axis,float(lev)/100)
    return x,v,dv,step
def body(x,r):
    i,j=cKDTree(x).query_pairs(r,output_type='ndarray').T
    _,lab=connected_components(coo_matrix((np.ones(len(i)),(i,j)),shape=(len(x),len(x))),directed=False)
    z=np.sort(np.bincount(lab))[::-1]
    return [z[0],z[1] if len(z)>1 else 0]
def probe_body(tag,frames=False):
    dst=path(tag);dst.parent.mkdir(exist_ok=True)
    if dst.is_file() and not frames:return
    x,v,dv,step=arr(tag);n=len(x);p=dz(x)@axis;r=p>0;nl=sum(~r);nr=sum(r)
    mu=nr*nl/n
    def mom(b):return mu*((b[r].mean(0)-b[~r].mean(0))@axis)
    a0=mom(v+dv)
    m=MD(x,v+dv,step);e0=m.E()
    table=[];shots=[];early=[]
    deep=np.abs(p)>=np.quantile(abs(p),.50)
    i,j=cKDTree(x).query_pairs(1.35,output_type='ndarray').T
    initial3=(v+dv).mean(0)
    for t in range(161):
        if t:m.run(round(.24/step))
        b=m.get('x');w=m.get('v');e=m.E()
        if frames:
            shots.append(b)
            if t<41:early.append(w)
        if t==160:bx=b;bv=w
        G=body(b,2.3);H=body(b,1.48)
        vlin=(w-initial3)@axis;K=.5*np.sum((w-initial3)**2)/n
        Kl=.5*np.mean(vlin**2)
        P=mom(w);Kp=P*P/(2*mu*n)
        temp=.5*np.mean((w**2).sum(1))
        shell=float(np.mean(vlin[deep]*np.sign(p[deep])))
        edge=np.mean(np.linalg.norm(b[i]-b[j],axis=1)<=1.35)
        gap=(b[r].mean(0)-b[~r].mean(0))@axis
        table.append([.24*t,*G,*H,P,P/a0,Kp,Kl-Kp,K-Kl,e/n-temp,(e-e0)/n,edge,gap,shell])
    m.close()
    if frames:
        q=np.load(dst)
        assert np.array_equal(bx,q['bx']) and np.array_equal(bv,q['bv'])
        (ROOT/'frames').mkdir(exist_ok=True)
        np.savez_compressed(ROOT/'frames'/(tag+'.npz'),x=shots,v_early=early)
        return
    labels='t big second core core2 P P_norm Kbulk Kotherlong Kperp U drift S gap vout'.split()
    cols=np.array(table)
    payload=dict(zip(labels,cols.T))
    dose=.5*np.sum(dv*(2*v+dv))/n
    np.savez(dst.with_suffix('.part.npz'),dv=dv,bx=bx,bv=bv,step=step,n=n,T=T(v),dose=dose,**payload)
    dst.with_suffix('.part.npz').replace(dst)
    print(tag,n,round(dose,5),stats(payload,n),flush=True)
def stats(d,n):
    late=slice(120,None)
    intact=bool(d['big'].min()>=.99*n and d['second'].max()<40)
    split=bool(d['second'][late].min()>=.20*n)
    early=bool(d['P_norm'][:41].min()<=.1)
    lateabs=float(np.abs(d['P_norm'][late]).mean())
    mech=bool(intact and early and lateabs<=.1)
    return int(intact),int(split),int(mech),round(lateabs,5)
def choose(level='090',limit=24):
    for hi in [8,16,24]:
        if hi>limit:break
        tags=[f'{i:02d}_p_{level}' for i in range(hi)]
        if not all(path(t).is_file() for t in tags):return
        q={t:np.load(path(t))for t in tags}
        z={t:stats(d,int(d['n']))for t,d in q.items()}
        test=[(abs(int(q[a]['n'])-int(q[b]['n'])),abs(float(q[a]['T'])-float(q[b]['T'])),a,b)for a in tags for b in tags if z[a][2] and z[b][1]]
        if test:
            n,temp,a,b=min(test)
            print('first block',hi,n,temp,a,b)
            return [a,b]
if __name__=='__main__':
    if sys.argv[1]=='choose':
        pair=choose(sys.argv[2])
        if pair:(ROOT/'pair.txt').write_text('\n'.join(pair)+'\n')
    else:probe_body(sys.argv[1],len(sys.argv)>2)
