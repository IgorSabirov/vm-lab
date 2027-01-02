"""Recompute the numerical and combinatorial headline checks from the standalone archive."""
import csv,math,sys,collections as C,re
from pathlib import Path
assert __debug__
root=Path(__file__).resolve().parent
def get(name,folder='layer_map/results'):
    with (root/folder/(name+'.csv')).open() as f:return list(csv.DictReader(f))
def index(name):return {int(row['row']):row for row in get(name)}
def count(rows,column):return C.Counter(int(z[column]) for z in rows)
def rotate(w,k):return w[k:]+w[:k]
def norm(w):return min(rotate(w,j) for j in range(len(w)))
def mask(w):return norm(''.join(str(int(bool(u&5))+2*int(bool(u&10))) for u in map(lambda a:int(a,16),w)))
rows=index('journal');success=index('execution');checks=index('optimal_checked')
assert len(rows)==len(success)==29126 and len(checks)==583
for lo,amount,bad in [(2,2508,0),(3,11188,160),(10,24608,4086)]:
    group=C.defaultdict(set)
    for r in rows.values():
        if int(r['minimum'])<=lo:group[r['Y']].add(r['X'])
    assert (len(group),sum(len(s)>1 for s in group.values()))==(amount,bad)
    if lo==3:dual={k for k,v in group.items() if len(v)>1}
assert len({(z['X'],z['Y']) for z in rows.values()})==28838
assert count(rows.values(),'clean_filter')=={1:28872,2:254}
assert sum(int(z['n_prefix'])>1 for z in rows.values())==194
assert all(z['n_prefix_word']=='1' and z['n_Y']==z['n_Y_E72'] and z['n_Y_d11']=='1' for z in rows.values())
tri=[rows[j] for j in (13460,13511,21381)]
assert len({z['X'] for z in tri})==3 and len({z['Y'] for z in tri})==1
assert all(z['n_O']=='4' and z['n_Y']=='3' and mask(z['X'])==mask(z['Y']) for z in tri)
for z in get('alternatives'):
    assert z['cost_Z_same_window']=='-1'
    assert any(int(rows[int(i)]['observed_steps'])>int(z['steps']) for i in z['other_rows'].split())
graph=get('graph','layer_plans')
for multi in '01':
    g=[row for row in graph if row['multi']==multi]
    assert len(g)==160 and {row['Y'] for row in g}==dual
    for z in g:
        assert z['cost0']==z['cost1']=='3'
        s,t=(set(z['first'+j].strip('/').split('/')) for j in '01')
        assert len(s)==len(t)==8 and not (s&t)
book={z['key']:z['symbol'] for z in get('codebook') if z['budget']=='10' and z['add_clean']=='1' and z['signal']=='D20recent'}
assert len(book)==752 and len(set(book.values()))==4
routes=get('routing20');pairs={(z['Y'],z['symbol']):z['X'] for z in routes}
assert len(pairs)==len(routes) and all(book[z['key20']]==z['symbol'] for z in routes)
assert max(C.Counter(z['Y'] for z in routes).values())==4
assert len(get('edges'))==5885
ctrl=get('controller')
assert len({(z['Y'],z['symbol']) for z in ctrl})==len(ctrl)==28838
assert {(z['Y'],z['X']) for z in ctrl}=={(z['Y'],z['X']) for z in rows.values()}
for z in ctrl:assert pairs.get((z['Y'],z['symbol']),z['X'])==z['X']
assert count(success.values(),'success')=={0:583,1:28543}
assert set(checks)=={i for i,v in success.items() if v['success']=='0'}
assert count(checks.values(),'horizon')=={20:297,30:248,31:38}
for z in list(checks.values())+[v for v in success.values() if v['success']=='1']:
    acts=z['program'].strip('/').split('/')
    assert len(re.findall('[AB]',z['program']))==int(z.get('price',z.get('edits')))
    assert min(int(a.split('@')[0]) for a in acts)>=1
for source in ['early','relax']:
    t=index(source)
    assert set(t)==set(checks) and all(z['hit']=='0' and z['stable']=='1' for z in t.values())
assert all(z['verdict'] in ('0','1') for t in (20,30,31) for z in get('tight'+str(t)))
assert count(get('exception_field'),'zero_infimum')=={0:583}
def corr(x):return [sum(a*b for a,b in zip(x,x[j:])) for j in range(len(x))]
for r in get('exception_field'):
    f=list(map(int,r['free_delta'].split()));b=list(map(int,r['correction_delta'].split()))
    assert corr([x-y for x,y in zip(f,b)]+b)!=corr(f+[0]*72)
sw=index('switch'); cas=index('cascade_checked');lp=index('loops_checked')
assert set(sw)==set(checks)==set(cas)|set(lp) and len(cas)==567 and len(lp)==16
assert all(sw[i]['stableX']==sw[i]['stableY']=='1' and sw[i]['phase']=='-1' for i in lp)
assert count(cas.values(),'period')=={36:561,72:6}
assert max(float(v['residual']) for v in cas.values())<0.000115432
assert count(lp.values(),'loops')=={1:8,2:4,4:4}
for z in lp.values():
    a,c,u=map(float,(z['abs_A'],z['abs_C'],z['abs_U']))
    k=int(z['loops']);assert u>0 and (abs(a-c)<=k*u and (k>=2 or u<=a+c))
    assert float(z['residual'])<7.71e-5
assert max(int(v['transitions']) for v in lp.values())==17539416
assert len(get('fourth','layer_echo'))==19944
for col in ['D5_same_W','D5_changed_W']:
    assert [int(r['phase']) for r in get('alignments') if float(r[col])>0]==[8,9]
print('OK. 29,126 paths, 28,838 control keys, 160 pairs of disjoint actions, 28,543 + 567 + 16 field certificates.')
