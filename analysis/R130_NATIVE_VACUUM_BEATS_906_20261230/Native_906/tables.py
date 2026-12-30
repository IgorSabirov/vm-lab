"""Turn native.cpp stdout into strata and reconcile with the two existing implementations."""
import csv,sys,math
from pathlib import Path
from collections import defaultdict,Counter
root=Path(__file__).resolve().parent
def read(p):
    with (root/p).open() as f:return list(csv.DictReader(f))
def save(p,header,items):
    with (root/p).open('w',newline='')as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(items)
def main(lines):
    if not __debug__:raise RuntimeError('use assertions')
    groups=defaultdict(list)
    for k,*rest in csv.reader(lines):
        if rest:groups[k].append(list(map(int,rest)))
    fields={'S':'d sign orbits inputs exits delayed events quartet_pre_checks trajectory_substeps',
            'P':'d sign colour simultaneous first_tag_delay first_tag_count read_after_full_delay read_mode events',
            'U':'d sign colour first_gate_delay first_gate_mode first_users_delay other_ports_at_gate source_cross_delay active_colour control_colour events',
            'T':'d sign exit simultaneous inputs'}
    names=dict(S='census',P='responders',T='exits',U='gates')
    assert set(groups)==set(fields)
    for key,rows in groups.items():
        assert all(len(r)==len(fields[key].split()) for r in rows)
        save('results/'+names[key]+'.csv',fields[key],rows)
    prior={(int(x['d']),int(x['sign'])):x for x in read('tests/prior_totals.csv')}
    ctrl=read('control/runs.csv')
    assert len(groups['S'])==len(prior)==14
    summary=Counter()
    for d,s,n,w,x,late,e,prechecks,steps in groups['S']:
        z=prior[d,s]
        assert (n,w,x,late)==(int(z['classes']),int(z['words']),int(z['exit']),int(z['exit'])-int(z['warning']))
        assert w==7**d and w-x==2*4**d+2*3**d-4*2**d+1
        assert n*d==sum(7**math.gcd(i,d)for i in range(d))
        slices=[(t,b,c) for j,k,t,b,c in groups['T'] if (j,k)==(d,s)]
        assert x==sum(c for t,b,c in slices) and e==sum(b*c for t,b,c in slices)
        assert prechecks==sum((3*abs(t)-(2 if s==1 else 0))*b*c for t,b,c in slices)
        if d<=4:
            assert Counter({(t,b):c for t,b,c in slices})==Counter((int(v['exit']),int(v['extra_splits'])) for v in ctrl if (int(v['d']),int(v['sign']))==(d,s) and int(v['exit']))
        for typ in 'PU':assert sum(r[-1] for r in groups[typ] if r[0:2]==[d,s])==e
        for j,k,c,b,t,how,r,m,count in groups['P']:
            if (j,k)!=(d,s):continue
            assert how==2
            assert (t,r,m)=={(1,1):(1,3,1),(1,2):(0,3,1),(-1,1):(2,4,1),(-1,2):(4,6,2)}[s,c]
        for j,k,c,g,mode,twin,num,cross,red,blue,count in groups['U']:
            if (j,k)!=(d,s):continue
            assert g==(3 if s==1 else 4) and mode==1 and num==2
            assert (red,blue)=={(1,1):(3,1),(1,2):(1,3),(-1,1):(3,2),(-1,2):(2,3)}[s,c]
            summary[s,c,g,red,blue]+=count
    save('results/summary.csv','sign colour gate_delay first_colour controls events',[(*k,v) for k,v in sorted(summary.items())])
    print('All 14 size/sign strata and 5586 named paths reconciled.',summary)
if __name__=='__main__':main(sys.stdin)
