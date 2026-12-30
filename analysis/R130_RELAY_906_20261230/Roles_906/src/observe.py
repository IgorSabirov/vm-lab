"""Trial all gauges; no query or role is read by the physical step."""
from family import *
from itertools import permutations
import json
KINDS=('3','C','12','84')
def read(path):return list(csv.DictReader(open(path+'.csv')))
def partition(E,I,s):
    flags=[];stats={}
    for t,h,i,j,m in I:stats.setdefault((i,j),[]).append((t,h,m))
    for m in KINDS:
        P={(i,j)for t,h,i,j,v in I if v==m}
        Q=sorted((t,h)for t,h,i,j,v in I if v==m)
        V=sorted((t,h)for t,h,i,j,x,y in E if (i,j)in P)
        flags.append((m,len(Q),len(P),int(len(P)==1 and Q==V)))
    return flags,stats
def classify(E,I):
    # Group by action multiset without supplying any choice of actors.
    flags,op=partition(E,I,-1)
    actors={p:tuple(sorted(m for t,h,m in a)) for p,a in op.items()}
    assert len(actors)==3 and all(len({p[f]for p in actors})==3 for f in [0,1])
    return actors
def pass_flags(E,I,s):
    hits=defaultdict(set);Y=defaultdict(set);H=defaultdict(set);D=Counter()
    for a,b,i,j,x,y in E:
        assert (a,b)not in H[i]
        H[i].add((a,b));hits[i,j].add((a,b))
        if x>=2 and y%2:Y[i].add((a,b))
    for a,b,i,j,m in I:D[a,b]+=s*(1 if len(m)==1 else -1)
    P={t for t in D if D[t]>0}
    allok=[]
    for i,u,j in product(range(3),repeat=3):
        # All A positions, all Y positions, all partners in turn.
        codeok=all((D[a,b],int((a,b)in Y[u]))==clock.code(x)for a,b,l,v,x,y in E if i==l)
        split=bool(P and Y[u]and hits[i,j]) and P|Y[u]|hits[i,j]==H[i] and sum(map(len,(P,Y[u],hits[i,j])))==len(H[i])
        allok.append((i,u,j,int(codeok),int(split)))
    return allok
def actions(w,s,rows):
    r=induct.find(w,s,3000);B,C=body(r)
    n,T,V=r['anchor'],r['duration0'],r['duration_slope']
    f,op=partition(B,C,s)
    P=[(i,j)for i,j,u,a,b in pass_flags(B,C,s)if a and b]
    for m,t,q,v in f:rows.append([w,s,r['kappa'],n,T,V,m,t,q,v,len(P)])
    return r,B,C
def run():
    traced=[];cl=[];full=[];hist=Counter();score=Counter();arrows=[];signatures=Counter();shifts=0
    links={x['word']:x for x in read('inputs/cuts')}
    ids={x['word']:x for x in read('geometry/positions')}
    for a in read('inputs/orbits'):
        w=a['representative'];pairset=[];both=set(product(range(3),repeat=2))
        for s in (1,-1):
            r,E,I=actions(w,s,traced)
            assert r['kappa']==a['k_plus' if s==1 else 'k_minus']
            ee,ii,_,_=dense_data(w,s,int(r['anchor']))
            for *_,i,j,x,y in E+ee:
                if x!=y:both.discard((i,j))
            t=Counter((i,j)for a0,b0,i,j,m in I)
            pairset.append(t)
            if s==-1: assert len(t)==3
        plus,minus=pairset
        print0=lambda d:' '.join(str(i)+str(j)for i,j in sorted(d))
        arrows.append([w,a['last_cut'],a['starts'],a['k_minus'],a['k_plus'],print0(minus),print0(both),int(set(minus)==both),sum(i in plus for i in minus)])
    # Every previous reverse block, no duration copied from saved phases.
    af=defaultdict(list)
    for x in read('inputs/affine'):
        af[x['word']].append((int(x['t0']),int(x['slope']),*map(int,x['pair']),x['type'],x['colours_or_mask']))
    for x in read('inputs/rays'):
        w=x['word'];r=induct.find(w,-1,1500);E,I=body(r)
        assert sorted(af[w])==sorted([(t,h,i,j,'E',str(a)+str(b))for t,h,i,j,a,b in E]+[(t,h,i,j,'I',m)for t,h,i,j,m in I])
        acts=classify(E,I);f=pass_flags(E,I,-1)
        rc=Counter(acts.values());hist[x['kappa'],str(sorted(rc.items()))]+=1
        code={(i,u)for i,u,j,a,b in f if a};select=[(i,u,j)for i,u,j,a,b in f if a and b]
        partitioners=[(i,u,j)for i,u,j,a,b in f if b]
        score[x['kappa'],len(code),len(select),len(partitioners)]+=1
        if x['kappa']=='6':
            assert not select
            continue
        assert x['kappa']=='2'
        tag={('12',):'M',('3','C'):'V',('C',):'U'}
        A={i:tag[o]for (i,j),o in acts.items()}
        B={j:tag[o]for (i,j),o in acts.items()}
        assert len(code)==len(select)==1
        i,u,j=select[0]
        assert A[i]+A[u]+B[j]=='MUV'
        time={(A[a]+B[b]):(t,h)for t,h,a,b,v,r0 in E}
        assert time['MU']==time['UM']
        assert {A[a]+B[b]for t,h,a,b,v,r0 in E if(v,r0)==(2,1)}=={'MV'}
        z=ids[w];xg,yg=map(int,[z['x'],z['y']])
        for k,v in acts.items():assert ''.join(map(str,k))==z[tag[v]]
        anchor=r['anchor'];S=xg+yg+2
        assert {k:(a-anchor,h)for k,(a,h) in time.items()}=={k:(v,0)for k,v in zip(('MM','MV','MU','VM','VV','VU','UM','UV','UU'),(S,xg+2,S+1,yg+2,2,yg+3,S+1,xg+3,S+2))}
        for a,b,c,cok,pok in f:
            signatures[A[a],A[b],B[c],cok,pok]+=1
        base=''.join(str(t) for t in [i,u,j])
        for p,q in product(permutations(range(3)),repeat=2):
            E1=[(a,b,p[t],q[h],v,j0) for a,b,t,h,v,j0 in E]
            I1=[(a,b,p[t],q[h],m)for a,b,t,h,m in I]
            check=pass_flags(E1,I1,-1)
            assert [(t,h,v)for t,h,v,a,b in check if a and b]==[(p[i],p[u],q[j])]
            shifts+=1
        cl.append([w,links[w]['last_cut'],xg,yg,z['M'],z['V'],z['U'],i,u,j,int(i==0 and u==2),int(base=='022'),len(partitioners),xg+2,yg+3,1 if xg<yg else 2 if xg>yg else 3])
    print('gate partitions',hist,'pass flags',score,'permutations',shifts)
    print('equal colours both ways',Counter((r[3],r[7],r[8]) for r in arrows))
    print('MUV',len(cl),'fixed positions',sum(t[10]for t in cl),sum(t[11]for t in cl),'trit',Counter(t[-1]for t in cl))
    write('branches','word sign kappa anchor T slope action count actors exact_E full_roles',traced)
    write('solutions','word orbit x y M V U A_line A_for_Y B_for_E old_A_Y old_all partitions MV VU colour_B_of_V_at_VU',cl)
    write('choices','line Y B_for_E oldcode partition starts',[(*k,v)for k,v in sorted(signatures.items())])
    write('paired','word orbit starts minus plus in_I_minus equal_forever identical I_plus_overlap',arrows)
if __name__=='__main__':run()
