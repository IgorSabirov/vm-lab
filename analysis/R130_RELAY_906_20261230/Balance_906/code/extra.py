"""Trajectory checks of asymmetric time averages and of saturated event codes."""
from pathlib import Path
from fractions import Fraction as F
import sys,csv
from asym import I,measure,out
from aliases import row,weight,dense,cut,marks
def direct(w,s,t0,dur,expected):
    z=dense.parse(w)
    total=[0,0]
    for j in range(t0+dur):
        y,z=dense.step(z,s)
        if j>=t0:
            total[0]+=sum((m&5)==5 for m,_,_ in y)
            total[1]+=sum((m&10)==10 for m,_,_ in y)
    assert total==expected,(w,s,t0,dur,total,expected)
def example(w,s):
    r=I.find(w,s,limit=1200)
    assert 'durations' in r
    measure(w,s,r['state'],r['p'],r['durations'],True,r['kappa'])
    z=out[-1]
    dt,inc=r['duration0'],r['duration_slope']
    st=r['state'];total=[0,0]
    for a,b in r['durations']:
        _,_,c=st
        total[0]+=c[:r['p']].count(3)*a
        total[1]+=c[r['p']:].count(3)*a
        k,st,_=I.tick(st,r['p'],s)
        assert k==a
    direct(w,s,r['anchor'],dt,total)
    direct(w,s,r['anchor']+dt,dt+inc,[total[j]+inc*z[11+j]for j in (0,1)])
    return [*z,r['anchor'],r['period_blocks'],*total]
def packet(w,s):
    z=dense.parse(w);records=[]
    for j in range(3*len(w)+4):
        y,z=dense.step(z,s)
        e=marks(y,s)
        A={a:(m&1)+2*int(bool(m&4))for m,a,b in y if a is not None}
        B={b:int(bool(m&2))+2*int(bool(m&8))for m,a,b in y if b is not None}
        records.append(({a:A[a]for a,b,_,_ in e},{b:B[b]for a,b,_,_ in e}))
    results=[]
    for j in range(3):
      for side in range(2):
        rec=records[j][side]
        assert sorted(rec.values())==[1,2,3]
        code=[]
        for i,c in sorted(rec.items()):
            t=next(t for t in range(j+1,len(records)) if i in records[t][side])
            xx,yy=c>>1,records[t][side][i]>>1
            z=1 if not xx else (2 if yy else 3)if s>0 or (t-j)%2==0 else (3 if yy else 2)
            assert z==c
            code.append((c,t-j,str(xx)+str(yy)))
        results.append([w,s,j,'AB'[side],*['/'.join(map(str,e))for e in sorted(code)]])
    return results
d=Path(sys.argv[1]);rows=[]
for w in ['012ED','10784A00','01AC2050']:
    for s in [1,-1]:
        a=example(w,s);print(w,s,a[5],a[13],a[14]);rows.append(a)
with (d/'limits.csv').open('w')as f:
    a=csv.writer(f,lineterminator='\n');a.writerow('word sign A B growing kappa duration0 time_weight events raw1A raw1B mean3A mean3B bitA bitB diff normalizedA normalizedB balance normalized anchor blocks initialSum3A initialSum3B'.split());a.writerows(rows)
with (d/'packets.csv').open('w')as f:
    a=csv.writer(f,lineterminator='\n');a.writerow('word sign step side colour1_gap_code colour2_gap_code colour3_gap_code'.split())
    for k in range(10):
        for s in [-1,1]:a.writerows(packet('3DE'+'A'*k,s))
