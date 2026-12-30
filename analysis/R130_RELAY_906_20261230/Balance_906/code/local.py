"""A local test for the six ambiguous classes. No names for A and B required."""
import itertools
from aliases import *
def orbit_all(w):
    m=''.join(format(verify.m(y,x),'X')for x,y in verify.parse(w)[::-1])
    return sorted({u[i:]+u[:i] for i in range(len(w))for u in [w,m]})
def trial(w,q,s,raw):
    z=dense.parse(w)
    assert (weight(w)=='2222')==q
    log=defaultdict(list);events=Counter();names=[set(),set()]
    for j in range(8):
        y,z=dense.step(z,s)
        cs=[{i:verify.decode(m)[0]for m,i,k in y if i!=None},
            {k:verify.decode(m)[1]for m,i,k in y if k!=None}]
        for i,k,x,ybit in marks(y,s):
            events[0,i]+=1;events[1,k]+=1
            one,two=cs[0][i],cs[1][k]
            assert (x,ybit)==(one//2,two//2)
            log[i,k].append((j,x,ybit,one,two))
            names[0].add(i);names[1].add(k)
    assert rot(tuple(z))==rot(tuple(dense.parse(w)))
    assert sorted(map(len,names))==[2,4] and len(log)==8 and set(log)==set(itertools.product(*names))
    f=0 if len(names[0])==2 else 1
    times=defaultdict(list)
    for pair,v in log.items():
        j,x,ybit,*_=v[0]
        times[pair[f]].append(((j if s>0 else -1-j)%8,(x,ybit)[f]))
    for t in times.values():
        t.sort()
        a=t[0][0]
        assert a in (0,1) and t==[(a+2*j,q^a^(j%2))for j in range(4)]
        assert all(c[f]==(3 if q else 1+a)for c in verify.parse(w)if c[f])
    for (i,k),v in log.items():
        assert len(v)==1
        j,x,ybit,a,b=v[0]
        A,B=events[0,i],events[1,k]
        assert sorted([A,B])==[2,4]
        fast=x if A>B else ybit
        gate=int(j%4 in (0,3))
        assert (gate==fast)==q
        raw[q].add((s,j,x,ybit,a,b))
        yield (w,int(q),s,i,k,j,A,B,x,ybit,a,b,fast,gate,int(gate==fast))
def joint(data):
    # exact support and probabilities for each fixed ambiguous O, sign
    z=Counter()
    for w,q,s,i,k,j,A,B,x,y,a,b,fast,gate,r in data:
        z[q,gate,a,b,int(B>A)]+=1
    assert sum(z.values())==256 and len(z)==16 and set(z.values())=={16}
    def table(d,cols):
        r=Counter()
        for key,m in d.items():
            v=tuple(key[i]for i in cols)
            r[key[0],v]+=m
        return r
    def blind(d,cols):
        r=table(d,cols)
        assert all(r[1,v]==r[0,v]for w,v in r)
    for cols in ((1,4),(2,3,4),(1,),(2,3),(4,)):blind(z,cols)
    partial=table(z,(1,2,3))
    assert all((partial[1,v]==partial[0,v])==(2 not in v[1:]) for w,v in partial)
    assert sum(n for (q,v),n in partial.items() if partial[1,v]==partial[0,v])==128
    sub={k:m for k,m in z.items() if 2 not in k[2:4]}
    assert sum(sub.values())==128 and len(sub)==8
    for cols in ((1,4),(2,3,4),(1,2,3)):blind(sub,cols)
    for (q,g,a,b,f),m in sub.items():
        assert sorted([a,b])==[1,3] and q==1^g^(a//2)^f
    assert len(set((g,a//2,f)for q,g,a,b,f in sub))==8
    return z
def main(dest):
    cases=list(csv.DictReader(open(dest/'special.csv')))
    data=[];raw=defaultdict(set)
    summary=[]
    for r in cases:
        cut=len(data)
        for field,q in [('mask1',True),('mask2',False)]:
            for w in orbit_all(r[field]):
                data.extend(trial(w,q,int(r['sign']),raw))
        for k,m in sorted(joint(data[cut:]).items()):
            summary.append([r['mask1'],r['mask2'],r['sign'],*k,m])
    with open(dest/'triple.csv','w')as f:
        c=csv.writer(f,lineterminator='\n');c.writerow('first second sign target phase colourA colourB fastB multiplicity'.split());c.writerows(summary)
    assert len(data)==3072
    assert len(set(r[0]for r in data))==192
    assert set(raw[True])&set(raw[False])
    assert set((s,j,b)for _,q,s,i,k,j,A,B,x,y,a,c,b,g,v in data)==set(itertools.product([-1,1],range(8),[0,1]))
    with open(dest/'local.csv','w')as f:
        c=csv.writer(f,lineterminator='\n');c.writerow('word target sign i k step countA countB xA xB colourA colourB fastbit gate verdict'.split());c.writerows(data)
    print('local tests',len(data),'example shared reading',min(raw[True]&raw[False]))
if __name__=='__main__':main(Path(sys.argv[1]))
