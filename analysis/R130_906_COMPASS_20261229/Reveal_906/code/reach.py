"""Full named classical G. Compare with the support of all three quantum laws
up to, and including, the first fork. Argument OUT is a new results directory."""
from pathlib import Path
import sys,csv,itertools as it,collections
base=Path(__file__).resolve().parents[1]/'inputs'
sys.path[:0]=[str(base/'engine'),str(base/'alt')]
import Hybrid_906 as H, internal as ref
from law import Ring,gate,rot,check_local,norm
if not __debug__:raise RuntimeError('assertions required')
O=Path(sys.argv[1]);O.mkdir(exist_ok=True,parents=True)
laws=('joint','plus','minus')
check_local()
def table(d):
    a=[]
    for m in range(16):
        full=[dict(gate(m,l,d))for l in laws]
        # Independent local transition table, pooling duplicates before checking support.
        for l,entry in zip(laws,full):
            q={}
            for u,x in ref.site(m,l,d<0):
                if not (m&5 and m&10):x=tuple(k*4 for k in x)
                q[u]=ref.r.add(q.get(u,(0,0)),x)
            assert q==entry,(l,d,m,q,entry)
            assert H.local(m,True,d<0) in q
        fork=H.local(m,True,d<0)!=H.local(m,False,d<0)
        assert all((len(x)>1)==fork for x in full)
        a.append((bool(m&5 and m&10),fork))
    return a
tables={d:table(d)for d in (1,-1)}
def save(file,cols,rows):
    with (O/(file+'.csv')).open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(cols.split());w.writerows(rows)
def go(z,d,n,mixed):
    fn,inv=(H.step,H.undo) if d>0 else (H.undo,H.step)
    lim=n*(2*n+1)+2
    T=tables[d]
    meet=hit=0
    for j in range(1,lim+1 if mixed else 2):
        q=H.forward(z,H.EPS) if d>0 else z
        if not meet and any(T[m][0] for u,m in q):meet=j
        forks=any(T[m][1]for u,m in q)
        y=fn(z)
        if n<=3 or j==1 or j>=lim:
            assert H.cyclic(H.word(inv(y)))==H.cyclic(H.word(z))
        if forks:
            hit=j
            assert not H.equal(y,fn(z,False))
            break
        z=y
    if mixed and d>0:assert 0<meet<=hit<=meet+1 and hit<=lim
    if not mixed:assert not hit and not meet
    return (meet,hit,j)
def run():
    rows=[];summary=[];examples=[];wh=collections.Counter()
    for n in range(1,5):
        agg=collections.Counter()
        for v in it.product(range(16),repeat=n):
            z=H.named(v);w=H.hx(z);m=all(H.groups(z))
            a,b=(go(z,d,n,m) for d in (1,-1))
            rows.append([w,n,int(m),*a,*b])
            if not m:continue
            for d,(h,f,k) in [(1,a),(-1,b)]:
                wh[n,d,f]+=1;agg[d,'active']+=int(bool(f));agg[d,'late']+=int(not f)
                agg[d,'max']=max(agg[d,'max'],f)
        for d in [1,-1]:
            N=16**n-2*4**n+1
            assert agg[d,'active']+agg[d,'late']==N
            summary.append([n,d,16**n,N,n*(2*n+1)+2,agg[d,'active'],agg[d,'late'],agg[d,'max']])
            print(*summary[-1],flush=True)
    assert len(rows)==69904
    save('all','word n mixed contact_pos fork_pos checked_pos contact_neg fork_neg checked_neg',rows)
    save('summary','n sign total mixed limit fork_found unseen largest_seen',summary)
    save('histogram','n sign first_fork count',[[*x,b]for x,b in sorted(wh.items())])
    for w in ['84','3','F','906','D06','90C','D0C','18','1A','069','0000']:
        s=H.named([int(x,16)for x in w])
        for d in [1,-1]:
            z=s;f,g=(H.step,H.undo) if d>0 else (H.undo,H.step)
            for k in range(1,33):
                q=H.forward(z,H.EPS) if d>0 else z
                y=f(z)
                assert H.equal(g(y),z)
                pre=z if d>0 else H.transport(H.layer(z,True,True),2,True)
                L=[t for _,t in q if tables[d][t][0]]
                examples.append([w,d*k,H.hx(z),H.hx(pre),len(L),sum(tables[d][t][1]for t in L),H.hx(y)])
                z=y
    save('examples','start t before pre_I contacts nontrivial after',examples)
if __name__=='__main__':run()
