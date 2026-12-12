from pathlib import Path
import subprocess,json,time,concurrent.futures as cf,sys
o=Path(sys.argv[1]).resolve()
src=Path(__file__).resolve().parent
subprocess.run(['g++','-O3','-std=c++17',str(src/'wave.cpp'),'-o',str(o/'wave')],check=True)
tasks=[]
for n in [1024,2048,4096,8192]:
    for md in ['shot','rec','bare']:
        scenarios=['C0.6'] if md!='bare' else []
        if n>=4096:
            scenarios+=['A']
            if md!='bare':scenarios+=['C0.3','B','C0']
            if md=='shot' and n==4096:scenarios+=['C0.1','C0.003','C0.01','C0.03','C1','C3']
        for tag in scenarios:tasks.append((n,md,tag,tag[1:] or '0',.6))
    if n<=4096:
        for eps in [.02,.01]:
            for sign in [-1,1]:
                for kind in range(2):
                    p=[.3,.6];p[kind]*=1+eps*sign
                    tag=f'p{kind}_{sign}_{eps}'
                    tasks.append((n,'extra',tag,*p))
def go(task):
    n,md,case,lam,L=task
    name=f'{md}_{n}_{case}'
    cmd=['./wave',name,'C' if md=='extra' else case[0],str(n),str(lam),str(L),'shot' if md=='extra' else md,'9','1','9.1']
    t=time.monotonic()
    a=subprocess.run(cmd,cwd=o,capture_output=True)
    (o/(name+'.log')).write_text(json.dumps(dict(cmd=cmd,seconds=time.monotonic()-t,err=a.stderr.decode(),exit=a.returncode)))
    a.check_returncode()
t=time.monotonic()
with cf.ThreadPoolExecutor(4) as pool:list(pool.map(go,tasks))
(o/'wave').unlink()
(o/'refine.json').write_text(json.dumps(dict(seconds=time.monotonic()-t,tasks=tasks),indent=2))
