from ablate import *
from itertools import product
from scipy.spatial import cKDTree
import json
def choose_masks():
    x,v,ids,masks,_,Z,R,C=initial()
    m=794;I=masks['target'];remote=np.setdiff1d(np.arange(m),I)
    rows=[r for r in csv.DictReader(open('../renewal/intact_sites.csv')) if r['s']=='half' and r['tag']=='2p' and r['j']=='13']
    pats=[set(map(int,(r['center']+' '+r['sites']).split()))for r in rows]
    cover={i:sum((1<<j) for j,p in enumerate(pats) if ids[i] in p) for i in I}
    ways={0:()}
    for i,s in cover.items():
        for h,path in list(ways.items()):
            key=s|h
            if key not in ways or len(ways[key])>len(path)+1:ways[key]=path+(i,)
    J=np.array(ways[(1<<13)-1])
    masks['min']=J
    a,b=cKDTree(x).query_pairs(2.30,output_type='ndarray').T
    r=np.linalg.norm(x[a]-x[b],axis=1)
    e=4*(r**-12-r**-6-(2.3**-12-2.3**-6))-(r-2.3)*24*(2.3**-7-2*2.3**-13)
    def change(idx):
        h=np.zeros(len(x),bool);h[idx]=True
        return -e[h[a]|h[b]].sum()-.5*(v[idx]**2).sum()
    for A,which in [(I,'remote'),(J,'mincontrol')]:
        goal=change(A);cand=[]
        for u in product(range(-1,2),repeat=3):
            if not any(u):continue
            for step in (3.5,5.,6.5):
                z=x[A]+step*np.array(u)/np.linalg.norm(u)
                D=cdist(z,x[remote])**2
                h=linear_sum_assignment(D)[1]
                i=remote[h]
                cand.append((abs(goal-change(i)),D[np.arange(len(A)),h].mean(),i))
        masks[which]=min(cand,key=lambda a:a[:2])[2]
    rows=[]
    for name,z in masks.items():
        rows.append(dict(name=name,changed_energy=change(z),count=len(z),overlap=len(set(z)&set(I)),damaged=sum(bool(t&set(ids[z]))for t in pats),indices=' '.join(map(str,z)),names=' '.join(map(str,ids[z]))))
    save('out/masks.csv',rows)
def readm():
    return {r['name']:np.array(list(map(int,r['indices'].split())),int) for r in csv.DictReader(open('out/masks.csv'))}
def act(inputs):
    name,sg,dt=inputs
    q=np.load('input.npz');ids=q['birth']*10000+q['serial']
    keep=np.setdiff1d(np.arange(len(ids)),readm()[name])
    x=q['gx'][keep];v=sg*q['gv'][keep]
    X,V,th=run(x,v,dt=dt,blocks=275,warm=250,temp=.222,save=25)
    np.savez_compressed(f'out/{name}_{sg}_{dt}.npz',x=X[[0,-1]],v=V[-1],th=th,ids=ids[keep])
    return inputs
def collect():
    xi,vi,ids,_,_,centers,R,C=initial();masks=readm()
    common=np.setdiff1d(np.arange(794),np.concatenate(list(masks.values())))
    rr=[]
    for name,sg,dt in product(masks,[1,-1],[.004,.002]):
        q=np.load(f'out/{name}_{sg}_{dt}.npz');mask=masks[name]
        keep=np.setdiff1d(np.arange(len(xi)),mask)
        assert np.array_equal(q['ids'],ids[keep])
        X=q['x'];th=q['th']
        for anchor,ix in [('common',common),('survivors',keep[keep<794])]:
            for stage,y in zip([0,66],X):
                old=y[np.searchsorted(keep,ix)]
                sc=score(y,ids[keep],(xi[ix],old),centers,R,C)
                U=polar(((xi[ix]-xi[ix].mean(0)).T@(old-old.mean(0)))[None])[0]
                A=R@U;f,T=choose(candidates(y),m=3)
                oriented=np.zeros(len(f),bool)
                for z in A:oriented |= align(np.broadcast_to(z,T.shape),T,1)
                rr.append(dict(dt=dt,sg=sg,mode=name,anchor=anchor,anchors=len(ix),t=stage,E=th[0,4],dE=max(abs(th[:,5]-th[:,4]))/len(y),orient=oriented.sum(),**sc))
    save('out/compare.csv',rr)
if __name__=='__main__':
    if sys.argv[1]=='collect':collect()
    else:
        choose_masks()
        with ProcessPoolExecutor(2) as p:
            for j,r in enumerate(p.map(act,product(['remote','min','mincontrol'],[1,-1],[.004,.002]))):print(j+1,r,flush=True)
