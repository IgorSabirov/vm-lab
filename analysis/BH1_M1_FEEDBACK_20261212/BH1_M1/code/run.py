from pathlib import Path
import math, numpy as np,subprocess,time,sys,json,platform,concurrent.futures as cf
from datetime import datetime,timezone
here=Path(__file__).resolve().parents[1]
o=Path(sys.argv[1]).resolve()
o.mkdir(parents=True,exist_ok=False)
for name in ("wave","reference"):
    p=here/("code/wave.cpp" if name=="wave" else "inputs/feedback.cpp")
    subprocess.run(['g++','-std=c++17','-O3',str(p),'-o',str(o/name)],check=True)
tasks=[]
strengths=[0,.003,.01,.03,.1,.3,1,3]
for mode in ['shot','rec','off','bare']:
    for N in [512,1024,2048]:
        cases=['A','B']+['C'+str(v) for v in strengths]
        if mode=='bare':cases=['A']
        if mode=='off':cases=['A','B','C0.1']
        if mode=='rec':cases=['A','B','C0','C0.03','C0.1','C0.3','C1']
        for case in cases:
            tasks.append((mode,N,case,.6))
def run(task):
    mode,N,c,L=task
    tag=f'{mode}_{N}_{c}'
    cmd=['./wave',tag,c[0],str(N),c[1:] or '0',str(L),mode,'9','1','9.1']
    t=time.monotonic()
    r=subprocess.run(cmd,cwd=o,capture_output=True)
    meta=dict(cmd=cmd,seconds=time.monotonic()-t,err=r.stderr.decode(),exit=r.returncode)
    (o/(tag+'.log')).write_text(json.dumps(meta))
    r.check_returncode()
start=time.monotonic()
with cf.ThreadPoolExecutor(4) as pool:list(pool.map(run,tasks))
for h in [2.5e-5,1.25e-5,6.25e-6]:
    cmd=['./reference','-','none',str(h),'1','.12','.1576','1','7.9119288929','-','9']
    res=subprocess.check_output(cmd,cwd=o)
    (o/f'ref_{h}').write_bytes(res)
for file in ['reference','wave']:(o/file).unlink()
(o/'runtime.json').write_text(json.dumps(dict(seconds=time.monotonic()-start,finish=datetime.now(timezone.utc).isoformat(),versions=[platform.python_version(),np.__version__,platform.platform(),subprocess.check_output(['g++','--version']).decode().splitlines()[0]],workers=4,tasks=tasks),indent=2))
