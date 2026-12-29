"""Independent checks of every stable continuation (named and mask implementations)."""
import sys,csv
from pathlib import Path
from collections import Counter
assert __debug__
sys.path.insert(0,str(Path(sys.argv[1])/'base/code'))
import r130_reference as R
output=Path(sys.argv[2])
def file(s):
    with (output/(s+'.csv')).open() as f:
        yield from csv.DictReader(f)
def dig(row,key):return tuple(map(int,row[key].split('.')))
def verify_tail(r):
    w=tuple(int(c,16)for c in r['positions'])
    m=dig(r,'zero_runs');d=dig(r,'increments');j=int(r['neutral_order'])
    assert len(w)==len(m)==len(d)
    assert all(v in(0,1)and (v==0 or k>=8)for k,v in zip(m,d))
    assert sum(d)in (1,2)
    g=dig(r,'gaps');assert len(g)==18 and len(set(g))==1
    def form(t):
        z=[]
        for a,b,h in zip(w,m,d):z+=[a]+[0]*(b+h*t)
        return tuple(z)
    def phase(t):
        z=form(t)
        assert z[0]&5 in(1,4)or z[0]&10 in(2,8)
        # No chosen branch is needed for the dynamical check.
        return R.named(z)
    for depth in (0,1,10):
        u=phase(depth);s=int(r['direction'])
        if s<0:u=R.transport(u,2)
        step,rev=(R.forward,R.backward)[::s]
        u1=step(u,(1,-1))
        assert R.equal(rev(u1,(1,-1)),u)
        if s<0:u1=R.transport(u1,2,True)
        assert R.cyclic(R.word(u1))==R.cyclic(form(depth+1))
    return sum(d)
def main():
    count=Counter()
    for r in file('kicks'):
        base=dig(r,'nominal');minus=dig(r,'smaller');plus=dig(r,'larger')
        allsame=[j for j,(a,b,c)in enumerate(zip(base,minus,plus))if a==b==c]
        assert plus[0]==base[0]+1==minus[0]+2
        if allsame:
            assert base[allsame[0]]==1 and allsame==list(range(allsame[0],9))
            count['meeting']+=1
        if len(set(base))==1:
            count['constant']+=1
            assert len(set(plus))==len(set(minus))==1
    assert count=={'meeting':5730,'constant':1954}
    rows=iter(file('tail_proof'));stats=Counter()
    for obs in file('repeat'):
        b,c=next(rows),next(rows)
        for a in (b,c):assert all(a[k]==obs[k]for k in ('ring','direction','position','movement'))
        assert tuple(int(k['variant'])for k in (b,c))==(0,1)
        assert dig(c,'gaps')[0]-dig(b,'gaps')[0]==int(obs['movement'])
        for row in (b,c):stats[verify_tail(row)]+=1
    assert not next(rows,None)
    assert stats=={1:7668,2:3488}
    print('PASS. Cases',count,'number of growing empty runs',stats,'direct transitions checked',sum(stats.values())*3)
if __name__=='__main__':main()
