"""Exact cross-checks and supplementary analyses. No update is driven by an observable."""
from pathlib import Path
import csv, math, hashlib, json
from itertools import product
from collections import Counter
from source import Hybrid_906 as G
from laws import *
root=Path(__file__).resolve().parent
def read(name):
    with (root/name).open()as fp:return list(csv.DictReader(fp))
def vac():
    cert=read('prior/runs.csv')
    assert len(cert)==280
    assert all(int(q['period_mod_rotation'])==2 and not int(q['I_changes']) for q in cert)
    tags=read('rhythm_cross/comparison.csv')
    assert list(map(lambda r:int(r['n']),tags))==list(range(1,129))
    totals={k:sum(int(r[k])for r in tags)for k in tags[0]}
    assert totals['slice_pairs']==2829056
    assert totals['even_shift']==totals['odd_shift']==1414528
    assert totals['nonuniform_fixed']==totals['nonuniform_list']==0
    assert totals['raw_equal']==16512
    # Follow L,R halves changing partners. Verify every phase in both directions.
    matches=[];products=[]
    for n in range(1,129):
        for s in (1,-1):
            visits=Counter()
            for t in range(2*n):
                h=s*t
                edges=set()
                for k in range(0,2*n,2):
                    left=(k+h)%(2*n);right=(k+1+h)%(2*n)
                    if left%2:left,right=right,left
                    edges.add((left//2,right//2))
                assert len(edges)==n
                visits.update(edges)
            assert len(visits)==min(n*n,2*n) and set(visits.values())=={n if n>1 else 2}
            matches.append([n,s,len(visits),n*n,min(visits.values()),max(visits.values())])
    # Product of independent cycles. Event-driven direct check at every return of ring 1.
    for n,m in product(range(1,129),repeat=2):
        g=math.gcd(n,m);l=math.lcm(n,m)
        for s in (1,-1):
            i=0;v=0
            while True:
                i+=1
                v=(v+2*s*n)%(2*m)
                if v==0:break
                assert i<=m
            assert i*n==l
            assert (2*n)*(2*m)==2*g*(2*l)
            products.append([n,m,s,2*i*n,2*g,0])
    write('pairing.csv','n sign observed_pairs possible_pairs min_visits max_visits',matches)
    write('product.csv','n m sign joint_list_period labelled_phase_orbits contact_edges',products)
    print('slices',totals['slice_pairs'],'ordered size pairs per sign',len(products)//2)
def conjugacy():
    # Counterexample search on the cyclic mask projection of all words up to length 3.
    def test(w,fn):
        st=G.named(w)
        return G.cyclic(G.word(fn(st)))
    funcs=[lambda z:G.interact(z,G.EPS),lambda z:G.transport(z,2),lambda z:G.transport(z,2,True),G.layer,lambda z:G.layer(z,inverse=True),G.step,G.undo]
    out=[];examples=[]
    for p,s,d in product([0,1],repeat=3):
        def f(m):
            if s:m=(m&5)*2+(m&10)//2
            if d:m=(m&3)*4+(m&12)//4
            return m
        def transform(w):return G.cyclic(tuple(map(f,w[::-1] if p else w)))
        errors=[0]*7
        seen=set();cnt=0
        for n in (1,2,3):
            for w in product(range(16),repeat=n):
                v=transform(w)
                cnt+=1
                for ix,(x,y) in enumerate([(0,0),(1,1),(1,2),(3,3),(3,4),(5,5),(5,6)]):
                    lhs=transform(test(v,funcs[x]));rhs=test(w,funcs[y])
                    if lhs!=rhs:
                        if ix not in seen:
                            fmt=lambda t:''.join('%X'%a for a in t)
                            examples.append([p,s,d,ix,fmt(w),fmt(lhs),fmt(rhs)])
                            seen.add(ix)
                        errors[ix]+=1
        assert (errors[0]==0)==(p^s^d==0)
        assert (errors[1]==0)==(p==s)
        assert (errors[2]==0)==(p!=s)
        assert (errors[3]==0)==(not d) and (errors[4]==0)==bool(d)
        assert (errors[5]==0)==(p==s and not d)
        assert errors[6]>0
        out.append([p,s,d,cnt,*errors])
    write('symmetry.csv','P S D words I Q Qinv L Linv G Ginv',out)
    write('witness.csv','P S D test_index input transformed reference',examples)
def counts():
    vals=read('data/sectors.csv')
    assert len(vals)==75072
    hist=Counter();comparison=[];tally=Counter()
    for x in vals:
        n,d,a,b=[int(x[k]) for k in ['n','d','A','B']]
        kind=x['type']
        assert (kind=='escape')==(a==b and (n+int(a==2 or a==1 and 0<d<n-1))%2==1)
        assert (kind=='distinct')==(a*b!=0 and a!=b)
        assert all((0<int(x[k])<=2*n)==(a==b) for k in ['first_p','first_m'])
        for z in 'pm':
            assert int(x['end_'+z])==n+int(x['split_'+z])-int(x['merge_'+z])
        hist[family(n),kind]+=1
        tally[n,kind]+=1
    for n in range(1,129):
        assert tally[n,'single']==6 and tally[n,'distinct']==6*n
        assert tally[n,'cycle']+tally[n,'escape']==3*n
    write('by_parity.csv','parity type inputs',[[*k,v]for k,v in sorted(hist.items())])
    labels={(x['family'],x['n'],x['sign']):x for x in read('data/labels.csv')}
    assert len(labels)==1532
    for x in read('data/named.csv'):
        if x['scope']!='full':continue
        key=x['label'],x['n'],x['sign']
        r=labels.pop(key)
        assert (x['predicted_first'],x['measured_first'],x['end_n'])==(r['first_signed'],r['first_signed'],r['end_n'])
        acts=[int(p.split('/')[1]) for p in x['events'].split()]
        assert int(r['splits'])==sum(e>0 for e in acts)
        assert int(r['merges'])==sum(e<0 for e in acts)
        comparison.append([*key,r['first_signed'],x['measured_first'],r['end_n'],x['end_n'],0,'OK'])
    assert not labels
    write('compare.csv','label n sign reduced_first named_first reduced_final_n named_final_n difference status',comparison)
    print('by parity',hist)
if __name__=='__main__':
    assert __debug__
    vac();counts();conjugacy()
