import os,sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'renewal'))
os.chdir(here.parent/"renewal")
from intact import full,check,components,S,edge,align,save,np,cKDTree
import csv,collections
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra,breadth_first_order,maximum_flow
os.chdir(here.parent/'renewal')
def read(f):return list(csv.DictReader(open(f+'.csv')))
def key(r):return r['s'],r['tag'],int(r['g']),int(r['k'])
def process(K):
 s,t,g,k=K;start=2*g-2;stop=2*k-2
 F=[];store=[set(),set()];lab=[(-1,-1),(-2,-2)];edges=[];old=None
 for j in range(start,stop+1):
    p=f'{s}_{t}_{j}';state=S(x=raw[p+'x'],ids=raw[p+'id'],i=orders[p+'fulli'],R=orders[p+'fullR'])
    a=components(state);a.sets=full(a);F.append(a)
    index={c:len(store)+i for i,c in enumerate(a.ids[a.i])}
    store+=[{c,*h} for c,h in zip(a.ids[a.i],a.sets)]
    lab.extend((j,c) for c in a.ids[a.i])
    if j==start:edges.extend((0,i,0) for i in index.values())
    if j==stop:edges.extend((i,1,0) for i in index.values())
    i,l=cKDTree(a.x[a.i]).query_pairs(1.35,output_type='ndarray').T
    R=a.R;h=a.x[a.i[i]]-a.x[a.i[l]]
    ok=align(R[i],R[l])&(abs((R[i,2]*h).sum(-1))<=.55)&(abs((R[l,2]*h).sum(-1))<=.55)
    for v,w in zip(a.ids[a.i[i[ok]]],a.ids[a.i[l[ok]]]):
        u,vv=index[v],index[w];edges.extend([(u,vv,1),(vv,u,1)])
    if old is not None:
        A,ix=old;E=check(A,a,edge(A,a))
        edges.extend((ix[c],index[c],0) for c in E.ids)
    old=a,index
 n=len(store)
 aa,bb,cost=map(np.array,zip(*edges))
 H=csr_matrix((cost+1,(aa,bb)),shape=(n,n))
 keep=set(breadth_first_order(H,0,return_predecessors=False))&set(breadth_first_order(H.T,1,return_predecessors=False))
 valid=sorted(keep);assert 0 in keep and 1 in keep
 I={a:b for b,a in enumerate(valid)}
 z=[(I[i],I[j],v) for i,j,v in edges if i in keep and j in keep]
 aa,bb,cost=map(np.array,zip(*z));n=len(I)
 active=collections.defaultdict(list)
 for i,p in enumerate(valid):
    for c in store[p]:active[c].append(i)
 def path(cut=()):
    msk=np.ones(n,bool)
    for uid in cut:msk[active.get(uid,[])]=False
    ok=msk[aa]&msk[bb]
    G=csr_matrix((cost[ok],(aa[ok],bb[ok])),shape=(n,n))
    d,p=dijkstra(G,indices=0,return_predecessors=True)
    if not np.isfinite(d[1]):return -1,[]
    h=1;chain=[]
    while p[h]!=0:
        h=p[h];chain.append(lab[valid[h]])
    return int(d[1]),list(reversed(chain))
 r,c=path()
 assert r>=0
 rec={k:v for k,v in zip(('s','tag','g','k'),K)}
 action=[];cuts=[]
 def checkcut(mode,cid):
    r,C=path(cid)
    action.append(dict(**rec,mode=mode,cut=' '.join(map(str,sorted(cid))),shortest=r,path=' '.join(f'{a}.{b}' for a,b in C)))
    return int(r<0)
 for uid in sorted(active):
    if checkcut('one',[uid]):cuts.append(uid)
 lost=0;tested=0
 for row in read('overlap'):
    if key(row)==K:
        lost+=checkcut('eight',list(map(int,row['shared'].split())));tested+=1
 # maximum number of vertex-disjoint 19-site center/time paths. They may share position IDs.
 v=np.arange(2,n)
 G=csr_matrix((np.r_[np.ones(len(aa),int)*n,np.ones(len(v),int)],(np.r_[aa*2+1,2*v],np.r_[bb*2,2*v+1])),shape=(2*n,2*n))
 flow=maximum_flow(G,1,2).flow_value
 cnt=collections.Counter(lab[i][0] for i in valid if i>=2)
 return dict(**rec,all_sites=len(store)-2,reachable=n-2,min_active_centers=min(cnt.values()),disjoint_centers=flow,atoms=len(active),essential=len(cuts),essential_ids=' '.join(map(str,cuts)),shortest=r,eight_tested=tested,eight_broken=lost,path=' '.join(f'{a}.{b}' for a,b in c)),action
raw=np.load('states.npz');orders=np.load('orders.npz')
main=[];allr=[]
for row in read('intact'):
 if int(row['bottleneck'])>0:
    out,act=process(key(row));print(out,flush=True);main.append(out);allr+=act
save(here/'summary.csv',main);save(here/'mask.csv',allr)
