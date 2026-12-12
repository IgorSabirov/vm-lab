import sys,subprocess,time,json,concurrent.futures as cf
from pathlib import Path
p=Path(sys.argv[1]).resolve()
src=Path(__file__).resolve().parent
subprocess.run(['g++','-std=c++17','-O3',str(src/'wave.cpp'),'-o',str(p/'wave')],check=True)
def go(task):
    n,tag,lam,mode=task
    nm=f'{mode}_{n}_{tag}'
    cmd=['./wave',nm,tag[0],str(n),str(lam),'.6',mode,'9','1','9.1']
    t=time.monotonic()
    r=subprocess.run(cmd,cwd=p,capture_output=True)
    (p/(nm+'.log')).write_text(json.dumps(dict(cmd=cmd,seconds=time.monotonic()-t,err=r.stderr.decode(),exit=r.returncode)))
    r.check_returncode()
tasks=[(i,'C0.45',.45,m) for i in [1024,2048,4096,8192] for m in ['shot','rec']]+[(2048,'C0.45',.45,'off')]
with cf.ThreadPoolExecutor(4) as pool:list(pool.map(go,tasks))
(p/'wave').unlink()
