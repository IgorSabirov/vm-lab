"""Coverage and connectivity of the shifted layers in H9 at t=24."""
from parallel import *
from inspect_graph import support
from detect import centers
def check():
    q=dict(np.load(I/'start.npz'));start=np.load(I/'H9.npz')['x'][3];n0=q['N'][0]
    old=support(data['neighbors9'][1800]-512)[0]
    ref=measure(start,q);a=ref[1][np.isin(ref[0],G[:3])]
    donor=np.linalg.eigh(a.T@a)[1][:,-1]
    rows=[]
    for case in ['initial_B','zero0','source-1','source1','foreign-1','foreign1']:
        x=start if case=='initial_B' else np.load(O/f'branch9_{case}.npz')['x'][-1]
        k,_,tr,N,e,_,_=look(x);R,d=fit(x,q);p=x@R+d
        tree=cKDTree(x);center=p[G[3:]].mean(0)
        for eps in (3,5,12):
            ids,n=centers(tr,N,e,eps);axes=n@R
            for tag,w,tol in [('N0',n0,8),('N0',n0,12),('N0',n0,16),('A',donor,5),('A',donor,8),('A',donor,12)]:
                ok=(angle(axes@w)<=tol)&(abs((p[ids]-center)@w)<=.55)
                marked=ids[ok]
                if len(marked):
                    z,lp=connected_components(cdist(x[marked],x[marked])<=1.35,directed=False)
                    hit=np.flatnonzero(np.isin(marked,G[3:]))
                    if len(hit):
                        lab=np.argmax(np.bincount(lp[hit]));selected=marked[lp==lab]
                    else:selected=np.array([],int)
                else:selected=np.array([],int)
                shells=[];dist=None;hitcnt=len(np.intersect1d(selected,G[3:]))
                if len(selected):
                    shells=np.unique(tree.query(x[selected],k=13)[1].ravel())
                    dist=cdist(x[selected],x[old]).min()
                rows.append(dict(case=case,eps=eps,axis=tag,tol=tol,offset=center@w,all_marked=len(marked),
                     connected=len(selected),target_centers=hitcnt,with_neighbors=len(shells),
                     old_centers=len(np.intersect1d(selected,old)),old_total=len(np.intersect1d(shells,old)),
                     nearest_old=dist,ids=' '.join(map(str,selected+512))))
    write('layer',rows)
if __name__=='__main__':check()
