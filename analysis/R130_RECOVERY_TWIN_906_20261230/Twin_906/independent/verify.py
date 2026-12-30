"""Compare all event boundaries against independent one-step dynamics."""
from pathlib import Path
import csv,sys,subprocess
from fractions import Fraction
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'core'))
import induct
assert __debug__
induct.setlaw('G')
rows=list(csv.DictReader((base/'results'/'affine.csv').open()))
assert len(rows)==8 and len({(r['word'],r['sign'])for r in rows})==8
def check(row):
    assert row['law']=='G' and row['mode']=='root'
    sig=int(row['sign']);w=row['word']
    p,z=induct.start(w,sig)
    assert p==7 and len(z[1])==8
    a=int(row['anchor_step']);b=int(row['block_steps'])
    t=0
    events=[(0,*z)]
    for _ in range(a+b):
        dt,z,_=induct.tick(z,p,sig)
        assert dt>=1
        t+=dt
        events.append((t,*z))
    dates=' '.join(str(v[0])for v in events)
    text=subprocess.run([sys.argv[1]],input=f'{w} {sig} {len(events)} {dates}\n',
                        text=True,check=True,capture_output=True).stdout
    output=text.splitlines()
    assert len(output)==len(events)
    for j,(line,(u,n,x,c))in enumerate(zip(output,events)):
        candidate=tuple(map(int,line.split()))
        assert candidate==(u,n,*x,*c),(w,sig,j,candidate,(u,n,*x,*c))
    assert events[a][0]==int(row['anchor_t'])
    assert events[-1][0]-events[a][0]==int(row['b'])
    assert events[-1][1]-events[a][1]==int(row['g'])
    assert events[a][-1]==events[-1][-1]
    assert Fraction(int(row['g'])**2,int(row['d']))==Fraction(row['value'])
    for phase,j in enumerate((a,a+b)):
        u,n,x,c=events[j]
        data.writerow([w,sig,phase,j,u,n,' '.join(map(str,x)),''.join(map(str,c))])
    return t,len(events)
with open(sys.argv[2],'w',newline='')as out:
    data=csv.writer(out,lineterminator='\n')
    data.writerow('word sign phase event_index elapsed length coordinates colours'.split())
    counts=[check(row)for row in rows]
print('rays',len(rows),'anchor states',2*len(rows),'single steps',sum(t for t,k in counts),
      'compared states',sum(k for t,k in counts),'mismatches',0)
