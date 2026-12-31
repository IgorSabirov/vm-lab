"""Post-processing only. No seed orientation supplied to the detector."""
from common import *
from grains import _match
from itertools import permutations
from concurrent.futures import ProcessPoolExecutor
axis=np.array([[1,1,1],[-1,1,1],[1,-1,1],[1,1,-1]])/np.sqrt(3)
twins=2*axis[:,:,None]*axis[:,None,:]-np.eye(3)
cos12=np.cos(np.deg2rad(12))
def bridges(x,k,O,tree=None):
    tree=tree or cKDTree(x)
    h=np.flatnonzero(k==2)
    indices=[]
    for m,nbr in zip(h,tree.query_ball_point(x[h],1.35)):
        f=[a for a in nbr if k[a]==1]
        indices.extend((m,a,b) for a,b in permutations(f,2))
    empty=(np.empty((0,3),int),np.empty((0,3)),np.empty(0))
    if not indices:return empty
    i,a,b=np.array(indices).T
    A=O[a];B=O[b];N=A@axis.T
    pa=np.einsum('ni,nij->nj',x[a]-x[i],N)
    pb=np.einsum('ni,nij->nj',x[b]-x[i],N)
    j,u=np.where(((pa>.5)&(pb<-.5))|((pa<-.5)&(pb>.5)))
    if not len(j):return empty
    err=_match((B[j].transpose(0,2,1)@A[j])@twins[u])[0]
    sel=err<=12
    return np.array([i[j],a[j],b[j]]).T[sel],N[j,:,u][sel],err[sel]
def centers(tr,N,e,bound=5):
    ids=np.unique(tr[e<=bound,0])
    if len(ids)==0:return ids,np.empty((0,3))
    H=np.zeros((max(ids)+1,3,3))
    S=e<=bound
    np.add.at(H,tr[S,0],N[S,:,None]*N[S,None,:])
    return ids,np.linalg.eigh(H[ids])[1][:,:,2]
def chain(hist,st,src):
    P={int(i) for i in src};union=P.copy();end=st;peak=len(P);born=set()
    for j in range(st+1,len(hist)):
        a=hist[j-1];b=hist[j]
        yes=np.isin(a['i'],list(P));d=b['y'][:,None]-a['y'][None,yes]
        near=(d*d).sum(-1)<=1.35**2
        align=abs(b['n']@a['n'][yes].T)>=cos12
        layer=abs(np.einsum('ijk,jk->ij',d,a['n'][yes]))<=.55
        P=set(b['i'][(near&align&layer).any(1)])
        if not P:break
        union|=P;end=j;peak=max(peak,len(P));born|=P-set(src)
    return end,peak,union,born
def qualify(s,j,r):
    if j+r>len(s):return set()
    return set.intersection(*(set(a) for a in s[j:j+r]))
def analyze_one(tag):
    import grains
    # Exposure is not used in this pass. The separate valley calculation uses the full function.
    grains._surface=lambda x,*a: np.zeros(len(x),bool)
    raw=get('raw/'+tag+'.npz');q=raw['x']
    ini=q[0,:225];hull=ConvexHull(ini).equations
    neigh=cKDTree(ini).query_ball_tree(cKDTree(ini),1.35)
    core=set(i for i,n in enumerate(neigh) if len(n)==13)
    deep=set(i for i in core if set(neigh[i])<=core)
    f=[];hist=[];rec=[]
    for j,X in enumerate(q):
        ids=largest(X);x=X[ids];t=cKDTree(x)
        z=analyze(x,min_size=8);k=z['class_id'];O=z['orientation']
        pair=[p for p in z['summary']['pairs'] if p['twin_candidate']]
        G=z['grain_id'];shared=set()
        if pair:
            good={frozenset((p['i'],p['j'])) for p in pair}
            for i,nb in zip(np.where(k==2)[0],t.query_ball_point(x[k==2],1.35)):
                ss=set(G[nb])
                if any(a<=ss for a in good):shared.add(ids[i])
        tr,N,e=bridges(x,k,O,t)
        tr=ids[tr]
        I,n=centers(tr,N,e)
        B=set(I)
        R,c,rmsd=reg(ini,X[:225])
        y=(X[I]-c)@R.T
        height=(y@hull[:,:3].T+hull[:,3]).max(1)
        near=t.query(X[I],13)[1][:,1:]
        nold=(ids[near]<225).sum(1)
        L=ids[k==2]
        sel=e<=5;u=tr[sel]
        fresh=np.all(u>=225,axis=1)
        nearold=cKDTree(X[:225]).query(X[u])[0].min(1)
        strict=set(u[fresh&(nearold>2.30),0]);fresh_ids=set(u[fresh,0])
        h=dict(i=I,n=n@R.T,y=y,tr=tr[sel],N=N[sel],e=e[sel],H=L,d8=shared,D12=set(tr[:,0]),
               height=height,nold=nold,fresh=fresh_ids,fresh2=strict)
        hist.append(h)
        f.append(dict(tag=tag,j=j,t=tm(j),n=len(x),seed=int((ids<225).sum()),rms=rmsd,fcc=(k==1).sum(),hcp=len(L),
            Hcore=len(set(L)&core),Hseed=(L<225).sum(),D12=len(h['D12']),D=len(I),D_seed=(I<225).sum(),D_core=len(B&core),
            D_deep=len(B&deep),D_in=(height<0).sum(),D_old12=(nold==12).sum(),D_fresh=len(fresh_ids),D_far=len(strict),
            D8_pairs=len(pair),D8=len(shared),D8_local=len(B&shared),D8_core=len(shared&core),
            D_ids=nums(I),H_ids=nums(L),D8_ids=nums(shared)))
    assert f[0]['hcp']==0 and f[0]['D']==0 and len(core)>0
    out=dict(tag=tag,C=len(core),deep=len(deep))
    for label,attr in [('H','H'),('D12','D12'),('D','i'),('D8','d8'),('D_new','fresh'),('D_far','fresh2')]:
        s=[h[attr] for h in hist]
        for r in [1,3]:
            sel=next(((j,tmp) for j in range(len(s)) if (tmp:=qualify(s,j,r))),None)
            name=label+str('_3' if r==3 else '')
            out[name]=tm(sel[0] if sel else None)
            if label not in ['D','H','D8']:continue
            cols=['ids','core','deep','seed','final_ids']
            if label=='D':cols+=['inside','closed','finish','peak','union','new_centers','new_gas','ever_ids_seen_in_final']
            for col in cols:out[name+'_'+col]=''
            if not sel:continue
            j,U=sel;h=hist[j]
            out.update({name+'_ids':nums(U),name+'_core':len(U&core),name+'_deep':len(U&deep),name+'_seed':sum(i<225 for i in U),name+'_final_ids':nums(U&set(s[-1]))})
            if label=='D':
                ok=np.isin(h['i'],list(U))
                end,peak,union,born=chain(hist,j,U)
                out.update({name+'_inside':(h['height'][ok]<0).sum(),name+'_closed':(h['nold'][ok]==12).sum(),
                            name+'_finish':tm(end),name+'_peak':peak,name+'_union':len(union),name+'_new_centers':len(born),
                            name+'_new_gas':sum(i>=225 for i in born),name+'_ever_ids_seen_in_final':nums(union&set(s[-1]))})
                for index,(i,a,b) in enumerate(h['tr']):
                    if i not in U:continue
                    idx=np.searchsorted(h['i'],i);x=q[j]
                    rec.append(dict(tag=tag,type=name,j=j,t=tm(j),center=i,flank_a=a,flank_b=b,angle_error=h['e'][index],
                        origin='deep' if i in deep else 'core' if i in core else 'skin' if i<225 else 'gas',
                        hull=h['height'][idx],nold=h['nold'][idx],nx=h['N'][index,0],ny=h['N'][index,1],nz=h['N'][index,2],
                        center_at_end=int(i in set(hist[-1]['i'])),positions=' '.join(map(str,x[[i,a,b]].ravel()))))
    for col in ['D8_pairs','D','hcp','D_core','D_deep','D_in','D_old12','D8_local','D8_core','D_seed','Hcore','Hseed']:
        for r in [1,3]:
            out[col+'_any'+str(r)]=tm(first([h[col]>0 for h in f],r))
        out[col+'_end']=f[-1][col]
    print(tag,out['H'],out['D'],out['D_3'],out['D8_pairs_any1'],out['D_core_any1'],flush=True)
    return f,out,rec
def main():
    f=[];s=[];d=[]
    with ProcessPoolExecutor(max_workers=int(sys.argv[1]) if len(sys.argv)>1 else 2) as pool:
        for a,b,c in pool.map(analyze_one,alltags):
            f.extend(a);s.append(b);d.extend(c)
    save('defect_frames',f);save('defect',s);save('witness',d)
if __name__=='__main__':main()
