"""Reconstruct the invariant from initial permutations, without performing any swap."""
import csv,sys
from pathlib import Path
root=Path(__file__).resolve().parents[1]
out=Path(sys.argv[1])
out.mkdir(exist_ok=False,parents=True)
def read(path):
    with (root/path).open() as f:return list(csv.DictReader(f))
states=read('inputs/slots.csv')
pairs=[[int(r['index']) for r in states if int(r['end'])==2*i] for i in range(4)]
assert all(len(p)==2 for p in pairs)
results={(r['mask'],int(r['site'])):r for r in read('runs/unit/variations.csv')}
control={}
with (out/'prior.csv').open('w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('mask site old_orbits different_cycles predicted_orbits actual_orbits full_predicted full_actual'.split())
    for r in read('runs/unit/comparison_old.csv'):
        mask=r['mask']
        perm=list(map(lambda x:int(x,16),r['old_images']))
        assert sorted(perm)==list(range(16))
        parts={};number=0
        for x in range(len(perm)):
            if x not in parts:
                number+=1
                while x not in parts:
                    parts[x]=number
                    x=perm[x]
        wins=0
        for i,(a,b) in enumerate(pairs):
            sep=parts[a]!=parts[b]
            pred=number+(-1 if sep else 1)
            ready=int(number==2 and sep)
            observed=results[mask,i]
            count=len(observed['new_cycles'].split('+'))
            actual=int(observed['whole'])
            assert count==pred and actual==ready
            wins+=ready
            w.writerow([mask,i,number,int(sep),pred,count,ready,actual])
        if r['new_lengths']=='8+8':control[mask]=wins
assert control=={'0000':4,'0110':2,'1001':2}
print('64/64 splice predictions verified')
print('Control 8+8:',sorted(control.items()))
