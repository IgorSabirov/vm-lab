from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
cases=[(m,mode,seed,kick,dt) for m in (.25,1.) for mode in ('fixed','langevin') for seed in (104,207) for kick in (0.,1.) for dt in (.05,)]
cases +=[(m,'fixed',104,1.,.025) for m in (.25,1.)]+[(m,'fixed',104,0.,.025) for m in (.25,1.)]
cases += [(.25,"fixed",104,kick,.05) for kick in (.25,2.)]
def path(m,mode,seed,kick,dt):return Path('data')/f'{mode}_m{m:g}_s{seed}_I{kick:g}_dt{dt:g}.csv'
def run(c):
    m,mode,seed,kick,dt=c
    subprocess.run(['./md','64','32',str(m),mode,str(dt),'1500',str(seed),str(kick),'.35',str(path(*c))],check=True)
if __name__=='__main__':
    with ThreadPoolExecutor(6) as pool:list(pool.map(run,cases))
