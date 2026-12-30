"""Audit classical G with D-controlled mode. Read E, length history, three-event phase encoding separately."""
from aliases import *
from itertools import product,permutations
from bisect import bisect_right
from cmath import exp
from math import log2
from phase_original import phase_rows,orders
import law
out=Path(sys.argv[1]);W=[''.join(x)for x in product('3679BCDEF',repeat=3)]
B=[w for w in W if weight(w)=='2222']
X=['6BD','BD6','D6B','E79','79E','9E7']
assert len(B)==36 and set(X)<=set(B)
def key(z):return rot(tuple((a,b)for _,a,b in z))
def feed(w,s,h):
    z=dense.parse(w);r=law.Ring(w);x=r.start
    tags=[];hits=[];force=[];alpha=0j;outcomes=[]
    for j in range(h):
        n=len(z)
        y,z=dense.step(z,s)
        edges=list(r.edges(x,'G',s))
        assert len(edges)==1 and edges[0][1]==(r.D,0)
        u=edges[0][0]
        pre=x if s==1 else u
        d=len(r.geom(pre))-len(pre)
        assert d==s*(len(z)-n)
        assert rot(law.word(u))==rot(cut(z))
        # Independent bare E on the named geometry, particle labels reconstructed by a lifted count per B.
        # For s=+ the A immediately opposite B_j is A_j. For s=- it is A_(j-1).
        # Backward E is the same passage on the reverse physical edge of I.
        # Compare occupied crossing places up to a common rotation by counts and by actual dense tags.
        ps=tuple((i,jj)for i,jj,*_ in marks(y,s))
        ec=sum(bool(m&5 and m&10 and m!=12) or (m==8 and pre[(k+1)%len(pre)][1]==4)for k,(_,m)in enumerate(pre))
        assert ec==len(ps)
        for i,b in ps:
            expected=(b-(s<0)+s*sum(any(bb==b for _,bb in it) for it in hits))%3
            assert i==expected
        alpha=(alpha+.5*d)*exp(-1j*s)-.5*d
        outcomes.append(alpha)
        force.append(d);hits.append(ps);x=u
    return tuple(force),tuple(hits),tuple(outcomes)
def pairs(e,k):
    return tuple(tuple(int(tuple(map(int,p))in z)for z in e[:k])for p in ('02','10','21'))
def split(keys,arr):
    d=defaultdict(list)
    for w in arr:d[keys[w]].append(w)
    return len(d),sum(len(a)==1 for a in d.values()),sum(len(a)*log2(len(a))/len(arr) for a in d.values()),*[' '.join(d[keys[w]])for w in ['6BD','E79']]
def writer(path,h,rows):
    with (out/(path+'.csv')).open('w')as o:
        wr=csv.writer(o,lineterminator='\n');wr.writerow(h.split());wr.writerows(rows)
def signatures(w,s):
    # Reuse M1 phase_symbol_v1 offline on E, no changes to G.
    events=[[]for _ in range(3)]
    z=dense.parse(w)
    for t in range(500):
        y,z=dense.step(z,s)
        for i,j,*_ in marks(y,s):
            if (i-j)%3==1:events[i].append(t)
        if min(map(len,events))>=11:break
    assert min(map(len,events))>=11
    # Fix the first 10 marks on each pair as the record, retaining endpoints and gaps.
    v=[l[:10]for l in events]
    q=[''.join(i for i,f in phase_rows(v,a))for a in orders]
    return v,q
if __name__=='__main__':
    law.check_local()
    data={(w,s):feed(w,s,8)for w in W for s in (1,-1)}
    assert all(k[0] in W for k in data)
    phase={(w,s):signatures(w,s)for w in B for s in (1,-1)}
    ph=[];rows=[];ranks=[]
    for w in W:
        for s in (1,-1):
            d,e,alphas=data[w,s];ac=alphas[-1]
            rows.append((w,s,' '.join(map(str,d)),*[''.join(map(str,k))for k in pairs(e,8)],repr(e),ac.real,ac.imag))
            if w in B:
                v,q=phase[w,s]
                ph.append((w,s,*[' '.join(map(str,k))for k in v],*q))
    for w in ['6BD','E79']:
        for s in (1,-1):
            for x in X:
                assert data[w,s][0]==data[x,s][0]
    for name,arr in [('six',X),('36',B),('729',W)]:
        for sn,ss in [('+',(1,)),('-',(-1,)),('both',(1,-1))]:
            d={w:tuple(data[w,s][0]for s in ss)for w in arr}
            e={w:tuple(data[w,s][1]for s in ss)for w in arr}
            for key,t in [('D',d),('E',e),('D+E',{w:(d[w],e[w])for w in arr})]:
                ranks.append([name,sn,key,*split(t,arr)])
            for idx,p in enumerate(['02','10','21']):
                pair={w:tuple(pairs(data[w,s][1],8)[idx]for s in ss)for w in arr}
                for key,t in [('E'+p,pair),('D+E'+p,{w:(d[w],pair[w])for w in arr})]:ranks.append([name,sn,key,*split(t,arr)])
            if arr!=W:
                for key,t in [('raw3x10',{w:tuple(tuple(map(tuple,phase[w,s][0]))for s in ss) for w in arr}),('v1six',{w:tuple(tuple(phase[w,s][1])for s in ss) for w in arr}),('v1one',{w:tuple(phase[w,s][1][0]for s in ss) for w in arr})]:
                    ranks.append([name,sn,key,*split(t,arr)])
    writer('observed','word sign D E02 E10 E21 full_E alpha_re alpha_im',rows)
    writer('phase','word sign T02 T10 T21 r012 r021 r102 r120 r201 r210',ph)
    writer('classes','pool sign channel classes unique H class6BD classE79',ranks)
    ref=list(csv.DictReader(open('ref/pair_channels.csv')))
    assert len(ref)==len(rows)
    for r,x in zip(ref,rows):
        assert (r['word'],int(r['sign']),r['A0B2'],r['A1B0'],r['A2B1'])==(x[0],x[1],*x[3:6])
    print('G and original labels match, 729 words x 2 signs x 8 ticks')
