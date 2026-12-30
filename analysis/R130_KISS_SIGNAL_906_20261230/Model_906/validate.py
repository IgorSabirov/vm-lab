"""Cross-check different simulations and report statistics without modifying the runs."""
import csv
from pathlib import Path
from collections import Counter
from itertools import permutations, product
root=Path(__file__).resolve().parent
def read(f):
    with open(root/(f+'.csv')) as stream:yield from csv.DictReader(stream)
def key(r):return tuple(r[k]for k in ('free_A','free_B','hit_A','hit_B'))
def check():
    law=('213','213','231','231')
    scanned={(key(r),int(r['sign'])):r for r in read('data/longer')}
    perms=[''.join(k)for k in permutations('123')]
    assert set(scanned)=={(k,s)for k in product(perms,repeat=4)if k[:2]!=k[2:]for s in (-1,1)}
    results=set()
    for (k,s),r in scanned.items():
        assert int(r['max_steps'])==700
        for v in r['surviving_times_abs'].split():
            assert int(r['starts_used'])==49 and 0<int(v)<=700
            results.add((k,s*int(v)))
    wins=set();ref={(key(r),int(r['t'])):r for r in read('rulecontrol/control')}
    refcount=0
    for r in read('rulecontrol/window'):
        k=key(r);t=int(r['t'])
        if k[:2]!=k[2:] and int(r['own_inputs'])==49:wins.add((k,t))
        if abs(t)==23:
            other=ref[k,t];refcount+=1
            assert all(r[f]==other[f]for f in ('own_inputs','own_colours'))
    assert refcount==2592 and wins==results and len(results)==2102
    assert {(k,t)for k,t in results if abs(t)>12}=={(law,-23)}
    assert max(abs(t)for k,t in results if k!=law)==12
    assert {t for k,t in results if k==law}=={-23,-2,1,4}
    table={int(r['t']):r for r in read('data/ensemble')}
    assert len(table)==1400
    assert {t:r['common']for t,r in table.items()if abs(t)>5 and r['common']}=={-23:'231'}
    assert {(t,int(r['agree4']))for t,r in table.items() if t in (-23,-46,23,26)}=={(-23,49),(-46,35),(23,35),(26,37)}
    assert sum(int(r['all_tags_pass'])for r in read('extend/extend')if r['d']=='2'and r['time']=='-23')==49
    examples={(int(r['time']),r['centers']):r['observed']for r in read('rulecontrol/examples')if r['law']=='.'.join(law)}
    assert examples=={(int(r['t']),r['w']):r['actual4'] for r in read('data/central') if abs(int(r['t']))==23}
    rows=list(read('data/minus23'))
    assert (len(rows),sum(int(r['needs_free'])for r in rows),len({r['w']for r in rows if r['needs_free']=='1'}))==(196,16,8)
    assert len({r['colours']for r in read('data/traces') if r['t']=='-22'})==47
    assert all(len(r['forecast'])==len(r['observed']) and r['forecast'] in 2*r['observed']for r in read('laws/forecast'))
    print('Nontrivial laws x signed times with full agreement',sorted(Counter(t for k,t in results).items()))
    print('Independent output checks passed.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('remove -O')
    check()
