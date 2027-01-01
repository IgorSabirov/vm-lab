"""Checks on existing tables. Does not integrate."""
from pathlib import Path
from collections import Counter
import csv, os, numpy as np
os.chdir(Path(__file__).resolve().parent)
read=lambda name:list(csv.DictReader(open(name+'.csv')))
data=read('measures'); assert len(data)==96*20
def take(h,s,mode='active'):
    q=[r for r in data if float(r['step'])==h and float(r['sigma'])==s and r['mode']==mode]
    assert [int(r['id']) for r in q]==list(range(96))
    return q
def classes(q,k=''):
    return tuple(r[k+'branch'] for r in q)
def count(q,k=''):
    c=Counter(classes(q,k))
    return tuple(c[x] for x in ('near','opposed','unsettled','passive'))
comp=read('comparison')
assert len(comp)==480 and all(r['actual']==r['expected'] and max(float(r[k]) for k in r if k.startswith('abs_'))<=1e-10 for r in comp)
for s,first,clean,restored in zip([.048,.012,.004,0],[(0,3,93),(21,16,59),(34,43,19),(36,60,0)], [6,36,38,36],[28,31,30,28]):
    for h in [.05,.025,.0125]:
        a=take(h,s)
        assert count(a,'first_')[:3]==first and count(a,'clean_')==(clean,96-clean,0,0)
        assert count(a,'restored_')[2]==96-restored
        for k in ['first_','clean_','restored_']:
            assert classes(a,k)==classes(take(.05,s),k)
        assert all(float(r['exit_index'])!=0 for r in a)
    for k in ['first_','clean_','restored_']:
        assert count(take(.05,s,'free'),k)[2]==96
    assert max(float(r['clean_energy']) for r in take(.05,s,'passive'))<2e-87
pulse=read('pulse');onset=read('onset')
assert len(onset)==386 and len(pulse)==768
assert classes(onset[:193])==classes(onset[193:]) and classes(pulse[:384])==classes(pulse[384:])
for h in [.05,.025]:
    for s,n in zip([.048,.012,.004,.0004],[90,92,93,96]):
        assert count([r for r in pulse if float(r['step'])==h and float(r['sigma'])==s])==(96-n,n,0,0)
    assert count([r for r in onset if float(r['step'])==h and r['trigger']=='small'])==(0,96,0,0)
    assert all(float(r['energy'])==0 for r in onset if r['trigger']=='rest')
assert len(read('prolonged'))==288
for s,n,m in zip([.048,.012,.004],[90,92,94],[10,8,5]):
    subset=lambda rows:[r for r in rows if float(r['step'])==.05 and float(r['sigma'])==s]
    a,b=subset(pulse),subset(read('prolonged'))
    assert count(b)==(96-n,n,0,0)
    assert sum(x!=y for x,y in zip(classes(a),classes(b)))==m
print('mechanics: checks passed')
