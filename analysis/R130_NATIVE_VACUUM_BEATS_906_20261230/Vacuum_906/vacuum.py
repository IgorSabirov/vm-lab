"""Run the unchanged Hybrid_906 update, observe without intervening."""
import csv, sys, json, hashlib, time, concurrent.futures
from pathlib import Path
from source import Hybrid_906 as G, dense as D
D.law='G'
ROOT=Path(__file__).resolve().parent
def save(f,fields,rows):
    with (ROOT/'data'/f).open('w',newline='') as fp:
        w=csv.writer(fp,lineterminator='\n');w.writerow(fields.split());w.writerows(rows)
def relabel(x,n):
    if x[0]=='atom':return ('atom',(x[1]+1)%n)
    return (x[0],*(relabel(y,n) for y in x[1:]))
def scan(arg):
    n,s,T=arg
    start=G.named((0,)*n)
    x=start; stripped=D.parse('0'*n)
    one=G.step if s>0 else G.undo
    inv=G.undo if s>0 else G.step
    seams=tuple((('v',('r',start[i][0]),('l',start[(i+1)%n][0])),0) for i in range(n))
    # Permute every atomic name uniformly, leaving no privileged position.
    mapping={u:relabel(u,n) for u,v in start+seams}
    per=period_list=0;rows=[];small=[]
    for t in range(1,T+1):
        y=one(x)
        before_i=x if s>0 else G.transport(G.layer(x,inverse=True),2,True)
        after_i=G.interact(before_i,G.EPS)
        masks=G.word(before_i)
        splits=sum(m in (3,12)for m in masks)
        merges=sum((m,masks[(i+1)%len(masks)])in ((1,2),(8,4)) for i,m in enumerate(masks))
        qbefore,stripped=D.step(stripped,s)
        assert tuple(v[0]for v in qbefore)==masks
        assert tuple(v[0]for v in stripped)==G.word(y)
        assert all(a is None and b is None for m,a,b in stripped)
        ca,cb=G.groups(y)
        k,phase=divmod(t,2);k%=n
        base=seams if phase else start
        expected=base[k:]+base[:k]
        mismatch=sum(a!=b for a,b in zip(y,expected))+abs(len(y)-len(expected))
        asym=sum((mapping.get(u),m)!=y[(i+1)%len(y)] for i,(u,m) in enumerate(y))
        changed=sum(a[0]!=b[0] for a,b in zip(x,y))
        inv_error=int(not G.equal(inv(y),x))
        if not per and G.equal(y,start):per=t
        if not period_list and y==start:period_list=t
        rows.append([n,s,s*t,len(y),ca,cb,splits,merges,int(before_i!=after_i),mismatch,asym,changed,inv_error])
        if n in (1,2,5,6):
            small.append([n,s,s*t,G.hx(y),repr(tuple(u for u,m in y))])
        assert len(y)==n and changed==n and not any(rows[-1][4:11]+[inv_error]),rows[-1]
        x=y
    assert per==2 and period_list==(2*n if T>=2*n else 0)
    return [n,s,T,per,period_list or '',n*T,*(sum(z[i] for z in rows) for i in range(4,13))],rows,small
def truth_tables():
    """Local table audit only. No nonempty trajectory is initialized."""
    rows=[]
    for m in range(16):
        one=G.named((m,))
        act=G.interact(one,G.EPS)
        split=G.hx(act) if len(act)==2 else '-'
        assert split=={3:'12',12:'84'}.get(m,'-')
        assert G.groups(one)==G.groups(act)
        for s in (1,-1):
            out=G.local(m,inverse=s<0)
            assert G.local(out,inverse=s>0)==m
            assert G.groups(G.named((out,)))==G.groups(one)
            rows.append([s,'%X'%m,'%X'%out,split,int(bool(out&5)),int(bool(out&10))])
    save('local.csv','sign mask L_out split A_out B_out',rows)
    rows=[]
    for x in range(16):
        for y in range(16):
            # Length two has two directed edges. Decode the edge actually merged from its name.
            z=G.named((x,y));a=G.interact(z,G.EPS)
            assert G.groups(z)==G.groups(a)
            forward=len(a)==1 and a[0][0]==G.join(z[0][0],z[1][0])
            assert forward==((x,y) in ((1,2),(8,4)))
            q=G.transport(z,2);qinv=G.transport(z,2,True)
            assert G.groups(q)==G.groups(z)==G.groups(qinv)
            rows.append(['%X'%x,'%X'%y,G.hx(a) if forward else '-',G.hx(q)[0],G.hx(qinv)[0]])
    save('edges.csv','left right directed_merge Q_at_edge Q_inverse_at_edge',rows)
def main():
    if not __debug__:sys.exit("Assertions required")
    for f,rec in json.loads((ROOT/'sources.json').read_text())['files'].items():
        assert hashlib.sha256((ROOT/f).read_bytes()).hexdigest()==rec['sha256']
    (ROOT/'data').mkdir(exist_ok=True)
    cfg=json.loads((ROOT/'plan.json').read_text())
    lo,hi=cfg['n_complete']
    jobs=[(n,s,2*n if n<=hi else cfg['steps_extra']) for n in [*range(lo,hi+1),*cfg['n_extra']] for s in cfg['directions']]
    truth_tables()
    with concurrent.futures.ProcessPoolExecutor(4) as pool:
        triples=list(pool.map(scan,jobs,chunksize=3))
    totals,frames,traces=zip(*triples)
    save('runs.csv','n sign steps period_mod_rotation period_list site_steps occupied_A occupied_B splits merges I_changes phase_misses asymmetries names_changed inverse_errors',totals)
    save('frames.csv','n sign t length occupied_A occupied_B splits merges I_changed phase_misses asymmetries names_changed inverse_errors',(r for f in frames for r in f))
    save('names.csv','n sign t masks names',(r for f in traces for r in f))
    for s in (1,-1):
        for tag,p in [('complete',lambda n:n<=hi),('extra',lambda n:n>hi),('all',lambda n:True)]:
            rows=[r for r in totals if r[1]==s and p(r[0])]
            print('sign',s,tag,'sizes',len(rows),'steps',sum(r[2]for r in rows),'site_steps',sum(r[5]for r in rows),'faults',sum(sum(r[6:13])+r[-1]for r in rows))
if __name__=='__main__':main()
