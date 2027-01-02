"""Classify two-write witnesses by tags, without using tags to select a read."""
from tagged import *
from csv import DictWriter
from collections import defaultdict
from multiprocessing import Pool

def canon(w):
    return min(w[i:]+w[:i] for i in range(len(w)))

def distance(a):
    return sum(1 if q[0]=='S' else -1 for q,x,y in a)

def opname(a):
    return ' '.join('/'.join(op) for op in a)

def partner(z,tag):
    for (a,_),(b,_) in z:
        if tag==a:return b
        if tag==b:return a
    raise AssertionError

def byword(arg):
    word,rows=arg
    # All witnesses run backwards. The full loop recovers the orbit of the base.
    x=start(word);base=[];clock=[];ops=[];can=[]
    for t in range(72):
        base.append(x)
        can.append(canon(show(x)))
        x,a,m,_=step_after_L(L(x,-1),-1)
        clock.append(m);ops.append(a)
    assert canon(show(x))==canon(word) and any(x[i:]+x[:i]==base[0] for i in range(len(x)))
    orbit=min(can)
    out=[]
    for r in rows:
        k,l=int(r['k']),int(r['l'])
        assert r['dir']=='-1'
        ports=dict(zip((k,l),map(patch,r['tweaks'].split())))
        y=base[k];writes=[];meet=[[],[]]
        for t in range(k,k+72):
            p=ports.get(t)
            # Every contact after each write through the first unequal I.
            for idx,(tag,_) in enumerate(writes):
                other=partner(y,tag)
                if other:meet[idx].append(str(t)+'/'+other)
            if p is not None:
                j,b=p
                assert y[j][b][0] and y[j][1-b][0]
                writes.append((y[j][b][0],y[j][1-b][0]))
            z=L(y,-1,p)
            if t==l: assert show(z)==r['alt']
            y,a,m,src=step_after_L(z,-1)
            assert m==clock[t%72]
            ref=ops[t%72]
            if a!=ref:
                assert t==l+int(r['first_I'])
                x,b,n,src0=step_after_L(L(base[t%72],-1),-1)
                assert b==ref and n==m
                delta=sorted(set(a)^set(ref))
                names={v for op,u,v in delta}|{u for op,u,v in delta}
                carriers={q[0] for q in writes}
                readers=names-carriers
                readby=[str(i+1) for i,(tag,_) in enumerate(writes) if tag in names]
                dd=distance(a)-distance(ref)
                assert dd==len(y)-len(x)
                rec=dict(start=word,orbit=orbit,k=k,l=l,w1=writes[0][0],w2=writes[1][0],
                         p1=writes[0][1],p2=writes[1][1],common=int(writes[0][1]==writes[1][1]),
                         read=t,read_write=' '.join(readby),reader=' '.join(sorted(readers)),
                         new=int(not readers.intersection(q[1] for q in writes)),
                         gap=l-k,age1=t-k,age2=t-l,meet1=' '.join(meet[0]),meet2=' '.join(meet[1]),
                         nmeet1=len(meet[0]),nmeet2=len(meet[1]),I=opname(ref),altI=opname(a),
                         removed=opname(sorted(set(ref)-set(a))),added=opname(sorted(set(a)-set(ref))),
                         N=len(x),altN=len(y),deltaSJ=dd,E=m)
                break
        else: raise AssertionError
        for index,h in enumerate([k,l],1):
            z=base[h];first=None
            for u in range(h,h+72):
                z,aa,mm,_=step_after_L(L(z,-1,ports[h] if h==u else None),-1)
                if aa!=ops[u%72] and first is None: first=u
                if mm!=clock[u%72]:
                    rec['singleI'+str(index)]=first
                    rec['singleE'+str(index)]=u
                    rec['deltaE'+str(index)]=mm-clock[u%72]
                    rec['singleOps'+str(index)]=opname(sorted(set(aa)^set(ops[u%72])))
                    break
            else:
                rec['singleI'+str(index)]=first
                rec['singleE'+str(index)]=None
        out.append(rec)
    return word,orbit,out

if __name__=='__main__':
    starts={r['start']:[] for r in DictReader(open('G3.csv'))}
    for r in DictReader(open('witness_pair.csv')):starts[r['start']].append(r)
    with Pool(4) as p:
        batch=p.map(byword,starts.items(),chunksize=15)
    records=[rec for w,orb,rows in batch for rec in rows]
    print('All orbits',len({orb for w,orb,rows in batch}))
    print('Witness orbits',len({r['orbit'] for r in records}))
    print('Witness words',len({r['start'] for r in records}),'events',len(records))
    with open('classify.csv','w') as f:
        writer=DictWriter(f,fieldnames=records[0].keys());writer.writeheader();writer.writerows(records)
    for names in ['common','new','age1','age2','gap','read_write','nmeet1 nmeet2','deltaSJ','N altN']:
        print(names,Counter(tuple(r[x] for x in names.split()) for r in records))
    print('carriers',Counter((r['w1'][0],r['w2'][0],r['w1']==r['w2']) for r in records))
    print('changed operations',Counter(tuple(' '.join(t[:2] for t in r[x].split()) for x in ('removed','added')) for r in records))
    print('both singles diverge in E',sum(all(r[x] is not None for x in ['singleE1','singleE2']) for r in records))
    print('single E coincide in time',sum(r['singleE1']==r['singleE2'] for r in records))

    print('single controls delta E',Counter((r['deltaE1'],r['deltaE2']) for r in records))
    print('second single change of I',Counter(tuple(t[:2] for t in r['singleOps2'].split()) for r in records))
    print('times single I1,I2,E relative to joint reading',Counter(tuple(r[x]-r['read'] for x in ('singleI1','singleI2','singleE1')) for r in records))
    print('orbits per sign of change in S-J',{e:len({r['orbit'] for r in records if r['deltaSJ']==e}) for e in (-1,1)})
