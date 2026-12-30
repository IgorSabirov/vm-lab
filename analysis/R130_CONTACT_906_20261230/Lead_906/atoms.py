"""Serial LAMMPS on distinct histories, exactly the old 1/8 LJ tick and W,R."""
from design import *
import loop
from sim import MD,init,core,sites,wrap,a,L
import numpy as np
def chosen():
    p=[(168,171)]
    for ids in (np.flatnonzero(core),np.flatnonzero(core),np.flatnonzero(~core)):
        occupied=set(sum(p,()))
        p.append(next((int(i),int(j))for i,j in it.combinations(ids,2) if not occupied.intersection([i,j]) and abs(np.linalg.norm(wrap(sites[i]-sites[j]))-a/np.sqrt(2))<1.e-10))
    assert p==PAIRS
def one(pair,seed,s,rate):
    lock();chosen();i,j=PAIRS[pair];loop.origin,loop.other=i,j
    md=MD(1/rate);x0,v0=init(seed,1,1);md.reset(x0,v0)
    E0=md.l.get_thermo('etotal')
    out=ROOT/'study'/str(rate);out.mkdir(parents=True,exist_ok=True)
    stem=f'{pair}_{seed}_{s}'
    rows=[];history={}
    def visit(idx,x,v,people,E):
        k=idx.bit_length()
        if s==1:x,v,E=loop.free(md,x,v,s)
        dvec=wrap(x[i]-x[j]);r=np.linalg.norm(dvec);n=dvec/r
        d=float((v[i]-v[j])@n)
        v1=v.copy();v1[i]-=d*n;v1[j]+=d*n
        pp=np.max(abs(v[i]+v[j]-v1[i]-v1[j]))
        de=abs((np.sum(v[[i,j]]**2)-np.sum(v1[[i,j]]**2))/2)
        assert max(pp,de)<1.e-11 and abs((E-E0)/E0)<.001
        history[idx]=d
        subsets=[[],[]]
        for z,b in people:
            z,_,a=rings.tick(z,s,b,-s*d<0)
            subsets[a].append((z,b))
        rows.append([idx,k,len(people),len(subsets[1]),d,r,L/2-max(abs(dvec)),pp,de,abs((E-E0)/E0)])
        if k==16:return
        for bit,h in enumerate(subsets):
            m=2*idx+bit
            if h or m==1<<k:
                u=v1 if bit else v
                nxt=loop.free(md,x,u,s)if s<0 else (x,u,E)
                visit(m,*nxt[:2],h,nxt[2])
    visit(1,x0,v0,[(tuple(dense.parse(w)),j)for w in words(seed)for j in range(3)],E0)
    save(out/(stem+'.csv'),'prefix k trajectories contacts d r gap err_P err_K err_E',rows)
    if seed==90602:
        z=dense.parse(NEW[0]);x=x0.copy();v=v0.copy();ind=1;ee=[]
        arr=[(loop.canon(z),x.copy(),v.copy())]
        vword=tuple(z)
        for k in range(1,17):
            z,x,v,ans=loop.tick(md,z,x,v,s,1,1)
            d=history[ind];vword,(_,_,_),hit=rings.tick(vword,s,0,-s*d<0)
            assert ans[0]==rings.canon(vword)and ans[4]==hit
            if hit:assert abs(ans[8]+s*d)<1.e-10
            ind=ind*2+hit
            arr.append((loop.canon(z),x.copy(),v.copy()))
        for k in reversed(range(16)):
            z,x,v,_=loop.tick(md,z,x,v,-s,1,1)
            q,ax,av=arr[k]
            dx=np.max(abs(wrap(x-ax)));dv=np.max(abs(v-av))
            assert q==loop.canon(z)and max(dx,dv)<1.e-6
            ee.append([k,loop.text(z),int(q==loop.canon(z)),dx,dv])
        save(out/('echo_'+stem+'.csv'),'returned_k word tags dx dv',ee)
    md.close()
    print('DONE',md.dt,stem,len(rows),flush=True)
if __name__=='__main__':one(*map(int,sys.argv[1:]))
