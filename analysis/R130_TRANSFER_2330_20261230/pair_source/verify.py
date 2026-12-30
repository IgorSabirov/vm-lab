"""Cross checks, correlations, exact capacities and evidence tables. Run after all other modules."""
import csv, json, sys, math
from collections import Counter,defaultdict
from fractions import Fraction
from pathlib import Path
from input import Hybrid_906 as hybrid
from affine import start,tick
dst=Path(sys.argv[1])
def rows(f):
    with (dst/f).open() as src:yield from csv.DictReader(src)
def table(f):
    with f.open() as src:return Counter(tuple(row) for row in csv.reader(src))
def same_ring(a,b):
    return len(a)==len(b) and a in b+b
ref=Path(__file__).absolute().parent/'input'
assert table(dst/'hist.csv')==table(ref/'geo_hist.csv')
print('Geo_906 exact histogram rows',len(table(dst/'hist.csv'))-1)
runs={(r['word'],r['law'],r['sign']):r for r in rows('runs.csv')}
assert len(runs)==4*22201
for r in rows('signed.csv'):
    a=runs[r['word'],r['law'],r['sign']]
    assert all(a[k]==r[k] for k in ('splits','merges'))
    assert a['triples']==r['raw_triples'] and a['eqP']==r['raw_eqP']
    assert int(r['raw'])+int(r['in_merge'])-int(r['hold'])==int(r['exits'])
    assert int(r['triples'])==int(r['pos'])+int(r['zero'])+int(r['neg'])
for r in rows('grid.csv'):
    assert r['triples']=='0' or int(r['min'])>=0
for r in rows('metrics.csv'):
    if r['sample']=='base' and r['law']=='C1' and r['sign']=='1' and r['clock']=='preI':
        assert r['eqP']==r['triples']
    if r['sample']=='base' and r['law']=='G' and r['T']=='256' and r['clock']=='preI' and r['subset']=='all':
        assert int(r['runs_any_failure'])==22201
checks=Counter()
for r in rows('trace.csv'):
    z=hybrid.named(tuple(int(d,16)for d in r['X']))
    g=r['law']=='G'
    s=int(r['sign'])
    a,b=(hybrid.step,hybrid.undo) if g else (hybrid.forward,hybrid.backward)
    op,rev=(a,b) if s>0 else (b,a)
    Y=z if s==1 else hybrid.transport(hybrid.layer(z,True,True) if g else z,2 if g else 1,True)
    assert same_ring(hybrid.hx(Y),r['Y'])
    result=op(z)
    assert same_ring(hybrid.hx(result),r['next'])
    assert hybrid.equal(rev(result),z)
    checks[r['law'],s]+=1
print('Original named engine: one-step Y,next and exact undo',checks)
A=json.load((dst/'certificates.json').open())
states={}
for r in list(csv.reader((dst/'dense_states.csv').open()))[1:]:
    w,s,k,t,n,*v=r
    states[w,int(s),int(k)]=(int(t),int(n),list(map(int,v[0::2])),list(map(int,v[1::2])))
contacts=defaultdict(list)
for r in rows('dense_events.csv'):
    contacts[r['word'],int(r['sign']),int(r['A']),int(r['B'])].append((int(r['t']),r['mask']))
long={(r['word'],int(r['sign']),int(r['t'])):r for r in rows('long.csv') if r['law']=='G'}
cnt=0
with (dst/'phase.csv').open('w') as f:
    writer=csv.writer(f)
    writer.writerow('word sign anchor p q h delta_L duration0 duration_slope kappa A B contacts_per_block mask_series t0 t1 t2 L_at_2pow20 S_B_at_2pow20 S_AB_at_2pow20'.split())
    for r in A:
        w=r['word'];s=r['sign'];p=r['p'];q=len(r['contacts'])//p
        a=r['anchor'];g=r['delta_L'];b=r['duration0'];d=r['duration_slope'];h=r['passages_per_pair']
        n,y,c=r['state'];dx=r['delta_x']
        assert Fraction(g*g,d)==Fraction(d,h*h)==Fraction(r['kappa'])
        for k in range(4):
            assert states[w,s,k]==(a+b*k+d*k*(k-1)//2,n+k*g,[u+k*v for u,v in zip(y,dx)],c)
        for i,ls in enumerate(r['contacts']):
            want=[(a+b*k+d*k*(k-1)//2+t+k*v,m) for k in range(3) for t,v,m in ls]
            seen=contacts[w,s,i//q,i%q]
            assert want==seen,(w,s,i,want[:4],seen[:4])
            cnt+=len(seen)
        ix=1 if w.startswith('23') else 0
        cal=r['contacts'][ix];t,v,m=cal[5 if w=='2330' and s==1 else 3 if w=='2330' else 0]
        times=[a+b*k+d*k*(k-1)//2+t+k*v for k in range(3)]
        assert times[0]+times[2]-2*times[1]==d
        last=long[w,s,2**20];u=int(last['L'])
        writer.writerow([w,s,a,p,q,h,g,b,d,r['kappa'],ix//q,ix%q,len(cal),''.join(v[2] for v in cal),*times,u,math.log2(math.comb(2*u,p+q)),math.log2(math.comb(u,p)*math.comb(u,q))])
        # Recompute length at every recorded dyadic time, using independent sparse coordinates.
        pp,state=start(w,s);assert pp==p;now=0;nexttime=1
        assert state[0]==len(w)
        while nexttime<=2**20:
            dur,state,_=tick(state,p,s);now+=dur
            while nexttime<=now and nexttime<=2**20:
                assert state[0]==int(long[w,s,nexttime]['L']),(w,s,nexttime)
                nexttime*=2
print('Symbolic and fully stepped dense comparison:',len(states),'tagged boundary states,',cnt,'contacts, 14 branches with 20 nonzero dyadic lengths')
assert len(states)==56 and len(A)==14
res=defaultdict(Counter)
for r in rows('bounds.csv'):
    group='base' if int(r['T'])==256 else 'tiny' if int(r['T'])==32 else 'witness'
    # A deliberate overlap of windows between cohorts never changes the result.
    if len(r['word'])>9 or int(r['T'])<32 or (len(r['word'])>4 and int(r['T'])==32):group='witness'
    d=res[group,int(r['sign'])]
    d['starts']+=1
    for k in ('full_windows','attained','all_windows'):d[k]+=int(r[k])
    assert int(r['max_gain'])<=int(r['K'])
    if group=='witness':assert int(r['first_gain'])==int(r['K'])
for k,v in res.items():print('Finite windows',k,v)
assert sum(v['starts'] for (k,s),v in res.items()if k=='witness')==16
for s in (1,-1):
    for t in [0]+[2**i for i in range(21)]:assert int(long['23302330',s,t]['L'])==2*int(long['2330',s,t]['L'])
for r in rows('long.csv'):
    assert int(r['L'])==len(r['word'])+int(r['splits'])-int(r['merges'])
    assert int(r['t'])==int(r['gains'])+int(r['losses'])+int(r['flat'])
print('Checks passed')
