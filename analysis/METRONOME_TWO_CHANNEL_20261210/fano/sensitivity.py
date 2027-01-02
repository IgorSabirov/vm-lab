"""Rebuild the original dynamics in isolated directories for parameter interventions."""
from pathlib import Path
import shutil, tempfile, subprocess, sys, os, csv, json
root=Path(__file__).resolve().parent
cases={'nominal':(1.,1.),'yaw_spring_plus_4pct':(1.04,1.),'pendulum_gravity_plus_4pct':(1.,1.04)}
out=[]
for case,(ky,kg) in cases.items():
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp)
        (d/'engine').mkdir(); (d/'data').mkdir()
        for p in (root/'engine').glob('*.py'):shutil.copy(p,d/'engine')
        for name in ('spectrum.py','origin_case.py','lift.cpp'):shutil.copy(root/name,d)
        src=(root/'engine'/'dynamics.cpp').read_text().replace('k*y[j]+c*y[6+j]',
                    f'k*(j==2?{ky}:1.)*y[j]+c*y[6+j]').replace('arm*g*st',f'{kg}*arm*g*st')
        (d/'engine'/'dynamics.cpp').write_text(src)
        p=d/'lift.cpp';p.write_text(p.read_text().replace('arm*g*st',f'{kg}*arm*g*st'))
        for name in ('engine/dynamics','lift'):
            subprocess.run(['g++','-fPIC','-shared','-O3','-std=c++17',name+'.cpp','-o',name+'.so'],cwd=d,check=True)
        s=subprocess.check_output([sys.executable,'origin_case.py'],cwd=d,text=True,env={**os.environ,'OPENBLAS_NUM_THREADS':'1'})
        for row in json.loads(s):out.append(dict(case=case,**row))
with (root/'data'/'parameter_controls.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
