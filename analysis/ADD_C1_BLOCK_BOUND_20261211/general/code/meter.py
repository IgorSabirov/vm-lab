"""Repeat the M1 readout at fixed calibration and recompute its bits from ticks."""
import csv, json, sys, subprocess, tempfile
from pathlib import Path
from collections import Counter
base=Path(__file__).resolve().parents[1]/'inputs/M1'
out=Path(sys.argv[1])/'meter'
out.mkdir()
ref=json.loads((base/'coefficients.json').read_text())
x,c=ref['reference'],ref['coeff']
rows=list(csv.DictReader((base/'controls.csv').open()))
assert len(rows)==56
scores={}
seen=set()
with tempfile.TemporaryDirectory() as wd, (out/'compare.csv').open('w',newline='') as f, (out/'ticks.csv').open('w',newline='') as g:
    writer=csv.writer(f)
    raw=csv.writer(g)
    keys=['E','T','E3','T3','mix']
    raw.writerow(['N','lam','d','tick','t','v'])
    writer.writerow(['N','lam','d','truth']+['ref_'+k for k in keys]+keys+['energy_residual','time_residual','different_bits'])
    subprocess.run(['g++','-O3','-std=c++17',str(base/'meter.cpp'),'-o','meter'],cwd=wd,check=True)
    for row in rows:
        n,lam,d=(row[k] for k in ['N','lam','d'])
        seen.add((int(n),float(lam),float(d)))
        stdout=subprocess.check_output(['./meter','trace',n,lam,'.6','0',d],cwd=wd,text=True)
        bits=list(map(int,stdout.split()[:5]))
        with (Path(wd)/'trace.csv').open() as stream:
            traces=list(csv.DictReader(stream))
        assert len(traces)==6
        for r in traces:
            raw.writerow([n,lam,d,r['tick'],r['t'],r['v']])
        t1,t3,t6=[float(traces[k]['t']) for k in (0,2,5)]
        v1,v3,v6=[float(traces[k]['v']) for k in (0,2,5)]
        t,e=t6/t1,(v6/v1)**2
        E=e-.94250965-c[1]*((v3/v1)**2-x[2])
        T=t-5.99231299-c[0]*(t3/t1-x[0])
        mixed=t-5.99231299-c[2]*(e-x[3])
        parsed=list(map(int,[e<.94250965,t>5.99231299,E<0,T>0,mixed>0]))
        correct=int(float(lam)>0)
        expected=[int(float(row[k])) for k in keys]
        diff=sum(v!=b for v,b in zip(bits,expected))
        writer.writerow([n,lam,d,correct]+expected+bits+[E,T,diff])
        assert bits==parsed==expected
        group=scores.setdefault(n, Counter())
        for k,v in zip(keys,bits):
            group[k]+=int(v==correct)
        group['n']+=1
assert seen=={(n,m,d*s) for n in (1024,2048) for m in (0,.45) for d in (3e-6,3e-5,7e-5,.00015,.0003,.0006,.0009) for s in (-1,1)}
print(json.dumps(scores,indent=2))
(out/'summary.json').write_text(json.dumps(scores,indent=2)+'\n')
