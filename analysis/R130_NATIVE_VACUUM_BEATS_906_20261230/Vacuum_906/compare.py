"""Join on (n, sign), compare by diagnostic, rule out missing rows."""
from pathlib import Path
import csv, json
from collections import Counter
root=Path(__file__).resolve().parent
def read(f):
    with (root/f).open() as fp:return list(csv.DictReader(fp))
def bykey(f):
    rows=read(f)
    m={(int(r['n']),int(r['sign'])):r for r in rows};assert len(m)==len(rows)
    return m
def main():
    assert __debug__
    a=bykey('data/runs.csv');b=bykey('vacuum_cross.csv')
    cfg=json.loads((root/'plan.json').read_text())
    sizes=set(range(1,129))
    assert set(b)=={(n,s) for n in sizes for s in (1,-1)}
    assert set(a)=={(n,s) for n in sizes|set(cfg['n_extra']) for s in (1,-1)}
    totals=Counter()
    frames={}
    for r in read('data/frames.csv'):
        n=int(r['n']);s=int(r['sign']);t=int(r['t'])
        totals[n,s]+=1
        assert t==s*totals[n,s] and int(r['length'])==int(r['names_changed'])==n
        assert all(r[k]=='0'for k in 'occupied_A occupied_B splits merges I_changed phase_misses asymmetries inverse_errors'.split())
        entry=tuple(v for k,v in r.items()if k not in ('sign','t'))
        if s==1:frames[n,t]=entry
        else:assert frames.pop((n,-t))==entry
    assert set(totals)==set(a) and not frames
    report=[]
    for (n,s),x in a.items():
        assert int(x['steps'])==totals[n,s]
        assert x['period_mod_rotation']=='2'
        assert int(x['site_steps'])==int(x['names_changed'])==n*totals[n,s]
        if n not in sizes:
            assert x['period_list']=='' and totals[n,s]==6
            continue
        y=b[n,s]
        assert int(y['ошибки'])==0
        for what,expected in [('period_list',2*n),('period_mod_rotation',2),('steps',2*n)]:
            ia=int(x[what]);ib=int(y[what])
            assert ia==ib==expected
            report.append([n,s,what,expected,ia,ib,abs(ia-ib),0,'OK'])
    with (root/'data/comparison.csv').open('w',newline='')as fp:
        out=csv.writer(fp,lineterminator='\n')
        out.writerow('n sign metric expected original half_tape abs_difference tolerance status'.split())
        out.writerows(report)
    print('Agreed:',len(report),'period and horizon checks;',sum(totals.values()),'frames.')
if __name__=='__main__':main()
