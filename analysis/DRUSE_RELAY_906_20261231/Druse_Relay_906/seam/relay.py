"""Spatial twin-chain audit. All particle IDs refer to original array fx (zero-based)."""
from pathlib import Path
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import breadth_first_order
import itertools,csv
import numpy as np
from scipy.spatial import cKDTree
from grains import _local,_match,_polar
P=Path(__file__).resolve().parent
OUT=P/'out';OUT.mkdir(exist_ok=True)
axes=np.array([[1,1,1],[-1,1,1],[1,-1,1],[1,1,-1]])/np.sqrt(3)
def write(name,records):
 with (OUT/(name+'.csv')).open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(records[0]),lineterminator='\n');w.writeheader();w.writerows(records)
def motifs(x,ids=None,subset=None):
 if ids is None:ids=np.arange(len(x))
 tree=cKDTree(x); k,O,_=_local(x,tree,.15,1.35)
 c=np.flatnonzero(k==2)
 if subset is not None:c=c[np.isin(ids[c],subset)]
 triples=[(i,a,b) for i,nb in zip(c,tree.query_ball_point(x[c],1.35)) for a,b in itertools.permutations([j for j in nb if k[j]==1],2)]
 i,a,b=np.array(triples,dtype=int).reshape(-1,3).T
 # n points to a. Changing the flank used for orientation is allowed.
 nn=np.zeros_like(x[i]); included=np.zeros(len(i),bool)
 for u in axes:
    n=O[a]@u
    ha=np.sum((x[a]-x[i])*n,axis=1); hb=np.sum((x[b]-x[i])*n,axis=1)
    ok=(ha*hb<0)&(abs(ha)>.5)&(abs(hb)>.5)
    ok&=_match(O[b].transpose(0,2,1)@(O[a]@(2*np.outer(u,u)-np.eye(3))))[0]<12
    assert not (ok&included).any()
    nn[ok]=n[ok]*np.sign(ha[ok,None]);included|=ok
 out={}
 for j in np.flatnonzero(included):
    ia,ib=a[j],b[j]; n=nn[j]
    if ids[ia]>ids[ib]:ia,ib,n=ib,ia,-n
    t=tuple(int(ids[q]) for q in (i[j],ia,ib))
    if t in out:n=out[t][0]+n
    out[t]=n,O[ia],O[ib]
 keys=sorted(out)
 return (np.array(keys,dtype=int).reshape(-1,3),np.array([out[k][0]/np.linalg.norm(out[k][0]) for k in keys]).reshape(-1,3),
         np.array([out[k][1:] for k in keys]).reshape(-1,2,3,3))
def angle(a,b):return _match(a.transpose(0,2,1)@b)[0]
def chain(K,N,U,Y,k,n,u,y,reg,origin,d,cut=1.4):
 # Uppercase source transported by global rotation on the old atoms.
 N=N@reg;U=reg.T@U;Y=Y@reg+origin
 imap={tuple(t):idx for idx,t in enumerate(k)}
 anchors=[];aligned=set();swapped=set();seen=set();ways={}
 if not len(k):return anchors,aligned,swapped,seen,ways
 # Precompute neighbours once. same index or adjacent atoms.
 near=np.eye(len(y),dtype=bool); pairs=cKDTree(y).query_pairs(1.35,output_type='ndarray')
 near[tuple(pairs.T)]=True;near[tuple(pairs.T[::-1])]=True
 e1=[];e2=[]
 for v,(c,a,b) in enumerate(k):
    m=near[c,k[:,0]]&(k[:,0]!=c)
    if not m.any():continue
    j=np.flatnonzero(m);A,B=k[j,1:].T
    # For any two nodes within 12 degrees of an unsigned reference,
    # the relative polarity equals the sign of their mutual dot product.
    same=n[j]@n[v]>0
    ii=j[(near[a,A]&near[b,B]&same)|(near[a,B]&near[b,A]&~same)]
    e1.extend([v]*len(ii));e2.extend(ii.tolist())
 graph=csr_matrix((np.ones(len(e1),dtype=np.int8),(e1,e2)),shape=(len(k),len(k)))
 graph.sort_indices()
 # Both triplets must be homologous w.r.t. the same oriented plane.
 for h,s in enumerate(K):
    root=imap.get(tuple(s))
    if root is None:continue
    dot=n@N[h]
    ok=(abs(dot)>np.cos(np.deg2rad(12)))&(abs((y[k[:,0]]-Y[s[0]])@N[h])<.55)
    idx=np.flatnonzero(ok)
    if root not in idx:continue
    q=(dot[idx]<0).astype(int)
    iA=u[idx,q];iB=u[idx,1-q]
    a,b=U[h]
    same=(angle(iA,a)<12)&(angle(iB,b)<12)
    flip=(angle(iA,b)<12)&(angle(iB,a)<12)
    good=idx[same]
    if root not in good:continue
    anchors.append(tuple(s))
    aligned.update(good.tolist());swapped.update(idx[flip].tolist())
    if not (d[good]>cut).any():continue
    g=k[good].copy();g[dot[good]<0,1:]=g[dot[good]<0,1:][:,::-1]
    r=np.searchsorted(good,root)
    order,prev=breadth_first_order(graph[good,:][:,good],r,directed=True)
    seen.update(good[order].tolist())
    for j in order[d[good[order]]>cut]:
        target=int(good[j]);path=[];rj=j
        while rj>=0:path.append(rj);rj=prev[rj]
        if target not in ways or len(path)<len(ways[target][0]):
            seq=g[path[::-1]]
            theta=np.rad2deg(np.arccos(np.minimum(1,abs(dot[good[path]])))).max()
            height=abs((y[seq[:,0]]-Y[s[0]])@N[h]).max()
            ways[target]=(seq,theta,height)
 return anchors,aligned,swapped,seen,ways
def inspect(x,y,keep,tag):
 m=len(x);old=y[:m]
 R=_polar((x-x.mean(0)).T@(old-old.mean(0)))
 trans=old.mean(0)-x.mean(0)@R
 K,N,U=motifs(x); k,n,u=motifs(y[keep],keep)
 d0=cKDTree(old).query(y)[0];d=d0[k].min(axis=1)
 roots,same,flip,linked,ways=chain(K,N,U,x,k,n,u,y,R,trans,d)
 data=[]
 for i in np.flatnonzero(d>1.4):
    c,a,b=k[i];r=ways.get(i)
    ring=np.unique(cKDTree(y).query(y[k[i]],13)[1])
    data.append(dict(tag=tag,c=c,a=a,b=b,d=d[i],deep=int(d[i]>2.30),stencil_size=len(ring),
      old_in_stencil=int((ring<m).sum()),stencil_distance=d0[ring].min(),
      registered=int(i in same),swapped=int(i in flip),linked=int(i in linked),
      edges=(len(r[0])-1 if r else ''),max_angle=(r[1] if r else ''),max_height=(r[2] if r else ''),
      route=' '.join('/'.join(map(str,t))for t in r[0]) if r else ''))
 counts=[]
 for cut in (1.40,2.30):
    z=[t for t in data if t['d']>cut]
    counts.append(dict(tag=tag,cut=cut,old=m,new=len(y)-m,old_motifs=len(K),surviving_old=len(roots),final_motifs=len(k),
       targets=len(z),centers=len(set(r['c'] for r in z)),**{q:len(set(r['c'] for r in z if r[q])) for q in ['registered','swapped','linked']}))
 return counts,data
def main():
 known={(r['tag'],r['mode']):int(r['n']) for r in csv.DictReader((P/'known_depth.csv').open())}
 counts=[]; data=[]
 for p in sorted((P/'in').glob('*.npz')):
    f=np.load(p);tag=p.stem
    print(tag,end=" ",flush=True)
    z,obs=inspect(f['x'],f['y'],f['keep'],tag)
    for row,mode in zip(z,['all_gt140','all_gt230']):
        assert row['centers']==known[tag,mode],(tag,row,known[tag,mode])
    counts+=z;data+=obs
 write('counts',counts);write('targets',data)
 for cut in (1.4,2.30):
    z=[r for r in counts if r['cut']==cut]
    print(cut,len(z),[(q,sum(t[q] for t in z),sum(t[q]>0 for t in z)) for q in ['targets','centers','registered','swapped','linked']])
    for t in z:
        if cut==2.30 and t['targets']:print(t)
if __name__=='__main__':main()
