from pathlib import Path
import csv, subprocess,sys,hashlib, tempfile
from scipy.optimize import brentq
here=Path(__file__).resolve().parent
source=(here/'meter.cpp').read_bytes()
assert hashlib.sha256(source).hexdigest()=='fc27ad128a741b6471816d44a1887dcfebd801bda8c89fcce5e5107bf45c60ea'
code=source.decode()
assert 'T=3.6' in code and 'ceil(2.15/h)' in code
# Continue after writing the same bit at tick 6. No change to evolution or decision.
code=code.replace('T=3.6','T=4.08').replace('      return 0;\n    }', '    } else {')
code=code.replace('<<",-1,-1\\n";','<<",-1,-1\\n";\n    }')
out=Path(sys.argv[1]).resolve()
out.mkdir(exist_ok=False)
(out/'extended.cpp').write_text(code)
results=[]
with tempfile.TemporaryDirectory() as wd:
 exe=Path(wd)/'test'
 subprocess.run(['g++','-std=c++17','-O3',str(out/'extended.cpp'),'-o',str(exe)],check=True)
 def go(N,lam,d,tag=None):
    txt=subprocess.check_output([str(exe),'log',str(N),str(lam),'.6','0',str(d)],cwd=wd)
    path=Path(wd)/'log.csv'
    if tag:(out/(tag+'.csv')).write_bytes(path.read_bytes())
    with path.open() as f: t,v=zip(*[(float(a['t']),float(a['v'])) for a in csv.DictReader(f)])
    assert len(v)==7
    return dict(N=N,lam=lam,d=d,v6=v[5],r3=(v[2]/v[0])**2,r6=(v[5]/v[0])**2,margin=float(txt.split()[5]),bit=int(txt.split()[2]),P7=t[6]-t[5],v7=v[6])
 for n in [1024,2048,4096,8192]:
    A=go(n,0,0,str(n)+'_A')
    for kind in ['v6','r6','fixed','same_launch']:
        if kind in ['v6','r6']:
            if n>4096:continue
            d=brentq(lambda z:go(n,.45,z)[kind]-A[kind],-2e-5,2e-5,xtol=5e-15)
        elif kind=='fixed':d=5.123994043826306e-6
        else:d=0.
        C=go(n,.45,d,str(n)+'_C_'+kind)
        assert A['bit']==0 and C['bit']==1
        if kind in ['v6','r6']: assert abs(A[kind]-C[kind])<5e-12
        change=1e9*(C['P7']-A['P7'])
        print(n,kind, C['v6']-A['v6'],C['r6']-A['r6'],change,C['v7']-A['v7'],flush=True)
        for case,p in [('A',A),('C',C)]:results.append(dict(case=case,match=kind,**p,delta_P7_ns=change))
with (out/'data.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(results[0]));w.writeheader();w.writerows(results)
# Counterfactual change in readout only, after trajectories have been computed.
with (out/'readout.csv').open('w') as f:
 w=csv.writer(f)
 w.writerow(['N','current','memory','v6','v1','v3','r6','r3','margin','bit'])
 for n in [1024,2048,4096,8192]:
    suffix='fixed' if n==8192 else 'v6'
    def speeds(tag):
        with (out/(str(n)+'_'+tag+'.csv')).open() as z:
            return [float(row['v']) for row in csv.DictReader(z)]
    pair={'A':speeds('A'),'C':speeds('C_'+suffix)}
    for label,ls in pair.items():
        for mem,ms in pair.items():
            r6=(ls[5]/ms[0])**2
            r3=(ms[2]/ms[0])**2
            delta=(r6-.94250965)-2.2521081932179547*(r3-.97797416587227193)
            assert (delta<0)==(mem=='C')
            w.writerow([n,label,mem,ls[5],ms[0],ms[2],r6,r3,delta,int(delta<0)])
