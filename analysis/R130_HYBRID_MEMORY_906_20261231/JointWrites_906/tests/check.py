"""Cross-check per orbit, not just grand totals. No tolerance on counts."""
import csv,collections,json
from pathlib import Path
C=collections.Counter
def rows(f):
    with open(f) as stream:yield from csv.DictReader(stream)
def key(x):return int(x['dir']),x['orbit']
assert Path('synch/G3.csv').read_bytes()==Path('inputs/G3.csv').read_bytes()
for neg,expected in [(False,0),(True,9972)]:
    s=-1 if neg else 1
    assert sum(int(x['I_only']) for x in rows('synch/pair.csv') if int(x['dir'])==s)==expected
out={}
for mode in ('actual','both'):
    graph={key(r):r for r in rows('allcol/'+mode+'_graph.csv')}
    other={key(r):r for r in rows('tests/'+mode+'.csv')}
    assert graph.keys()==other.keys() and len(other)==1468
    costs=C();phases=C();later=C()
    for r in rows('allcol/'+mode+'_paths.csv'):
        costs[key(r),int(r['minimum'])]+=1
        later[key(r),int(r['minimum_delayed'])]+=1
        phases[int(r['dir'])]+=1
        assert bool(r['path_preI'])==(int(r['minimum'])>=0)
    for k,g in graph.items():
        t=other[k]
        for x in ('visited','stopped','edges'): assert g[x]==t[x], (k,x)
        for i in range(11):assert costs[k,i]==int(t['m'+str(i)]),(k,i)
    for d in (1,-1):
        subset=[k for k in graph if k[0]==d]
        assert len(subset)==734 and phases[d]==32922
        spec=[sum(costs[k,i] for k in subset) for i in range(11)]
        assert spec[:2]==[0,0]
        if d==1:assert not sum(spec)
        else:assert spec[2]==2532
        orbits=[sum(any(costs[k,j] for j in range(2,i+1)) for k in subset) for i in range(2,11)]
        lags=[sum(later[k,i] for k in subset) for i in range(11)]
        delayed_orbits=[sum(any(later[k,j] for j in range(2,i+1)) for k in subset) for i in range(2,11)]
        num={col:sum(int(graph[k][col]) for k in subset) for col in ('P','visited','stopped','active','edges')}
        out[mode+str(d)]=dict(**num,delayed=sum(lags),delayed_orbits=delayed_orbits,reachable=sum(spec),unreachable=phases[d]-sum(spec),minimum=spec,cumulative_orbits_from_2=orbits)
for d in (1,-1):
    rowsd=[r for r in rows('allcol/phases.csv') if int(r['dir'])==d]
    summary={x:sum(int(r[x]) for r in rowsd) for x in ('sameI_now','dE_now','dE_later','unresolved','return')}
    assert len(rowsd)==31428 and sum(summary.values())==31428*59049
    assert summary['unresolved']==0 and summary['return']==32922
    out['full'+str(d)]=summary
signals=list(rows('bridge/witness_signal.csv'))
assert sum(int(x['cases']) for x in signals if int(x['first_W_default'])>=0)==4948
assert sum(int(x['cases']) for x in signals if int(x['first_W_default'])<0)==5024
assert all(int(x['n_changed_A'])==2 for x in signals)
assert sum(int(x['cases']) for x in rows('bridge/field.csv'))==9972
ch=list(rows("tests/channels.csv"))
assert len(ch)==out['actual-1']['reachable']
assert all(0<=int(x['first_length'])<=10 and int(x['first_active'])>=1 for x in ch)
out['length_latency']=dict(sorted(C(int(x['first_length']) for x in ch).items()))
out['W_latency_from_changed_I']=dict(sorted(C(int(x['first_active']) for x in ch).items()))
print(json.dumps(out,indent=2))
