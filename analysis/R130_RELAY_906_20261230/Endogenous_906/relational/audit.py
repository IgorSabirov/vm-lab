"""Relative partner rank monitored on existing colour wires. No write-back."""
from phase import *
def eventcheck(w,s,pre,tail,T):
    events=[]
    for b in clock.forecast(w,s,T+1):
        if min(r[0].t for r in b.values())>=T:break
        for (i,j),(e,*_) in b.items():
            if e.t<T:events.append((e.t,i,j+3,clock.color(e.a),clock.color(e.b)))
    else:raise AssertionError
    assert sorted(events)==sorted(pre+tail)
    return len(events)
def diag(z,s):
    N,X,C=z
    ops=[]
    for i in range(3):
        for j in range(3,6):
            if X[i]==X[j] and C[i]==C[j]and C[i]in (1,2):
                ops.append((i,j-3,C[i]))
    return ops
def split(w,s,r,b):
    p,x=induct.start(w,s);t=0
    assert p==3 and s==-1
    while t<int(r['anchor']):
        dt,x2,c=induct.tick(x,p,s)
        yield [t,0,x,c];t+=dt;x=x2
    assert t==int(r['anchor'])
    n,X,C=x
    f=induct.Aff(n,b['delta_L']),tuple(induct.Aff(i,j)for i,j in zip(X,b['delta_x'])),C
    u=induct.Aff(t)
    for _ in range(int(r['steps'])):
        dt,f2,c=induct.tick(f,p,s)
        yield [u.a,u.b,f,c];f=f2;u+=dt
def run():
    stats=[];kern=[];samples=[];op=[];counts=Counter();pairs_seen=Counter()
    for r in csv.DictReader(open('classify.csv')):
        if r['period']: continue
        w,s=r['word'],int(r['sign'])
        pre,tail,b,blk=collect(r)
        T=int(r['anchor'])+2*b['duration0']+b['duration_slope']
        n=eventcheck(w,s,pre,tail,T)
        samples.append([w,s,r['anchor'],b['period_blocks'],b['duration0'],b['duration_slope'],b['delta_L'],b['kappa'],n])
        for a,m,i,j,x,y in blk:kern.append([w,s,a,m,i,j-3,x,y])
        for q in range(6):
            before=lines(pre,q); after=lines(tail,q)
            allr=before+after
            assert all((b[1]-a[1])%3==(-s if q<3 else s)%3 for a,b in zip(allr,allr[1:]))
            fail=list(slips(allr,s))
            h=len(after)//2
            st=fail[len(before):len(before)+h]
            assert st[:-1]==fail[len(before)+h:] and h==3*b['passages_per_pair']
            m='AB'[q//3]+str(q%3)
            fixed=len({(i,x) for t,i,x,y in after})==3 and len({x for t,i,x,y in after})==3
            assert fixed==(not any(st))
            if fixed:assert not any(fail)
            even=sum((v[0]-u[0])%2==0 for u,v in zip(after[:h],after[1:h+1]))
            stat=[w,s,m,h,sum(st),sum(fail[:len(before)]),even,''.join(str(v[2])for v in after[:h]),''.join(str(v[1]) for v in after[:h]),''.join(map(str,st))]
            stats.append(stat);counts[(s,h,sum(st))]+=1
        if w=='7BC'and s==-1:
            # Full input prefix and every event in the repeating block.
            for t,beta,z,c in split(w,s,r,b):
                passes=list(events(z,s));dec=diag(z,s)
                assert len(dec)==sum(c[:2]) and sum(c[2:])==0
                active=set((i,j)for i,j,x in dec if x==2)
                pairs=set((i,j-3)for i,j,x,y in passes)
                assert ((2,1)in pairs)==((0,2)in pairs)==((1,0)in pairs)
                assert ((2,1)in pairs)==any(i==2 and x>=2 and y%2 for i,j,x,y in passes)
                for i,u,x,y in passes:
                    j=u-3
                    assert x%3==(-i-j)%3 and y%3==(1+i+j)%3
                    assert ((i,j)in active)==(x==y==2)==((i+j)%3==1)
                for i,j,x in dec:
                    assert (i+j)%3==1
                    if t>=int(r['anchor']):pairs_seen[i,j,x]+=1
                if dec or passes:
                    op.append(['prefix' if t<int(r['anchor'])else 'block',t,beta,
                      ' '.join(f'{i}{j-3}:{x}{y}'for i,j,x,y in passes),
                      ' '.join(f'{i}{j}:{x}{x}'for i,j,x in dec)])
    assert len(stats)==288 and sum(n for (s,h,m),n in counts.items() if m==0)==18
    assert pairs_seen==Counter({(i,j,x):1 for i,j in [(0,1),(1,0),(2,2)]for x in [1,2]})
    write('phase','word sign tag events slips early_slips even_gaps colours partners slip_mask',stats)
    write('totals','sign E_per_block slips lines',[(*k,v)for k,v in sorted(counts.items())])
    write('verified','word sign anchor steps duration slope g kappa independent_crossings',samples)
    write('pulses','word sign j0 slope A B a b',kern)
    write('role','part j0 slope E_colours split_colours',op)
    print(len(stats),'carrier certifications,',sum(x[-1]for x in samples),'events independently compared')
if __name__=='__main__':run()
