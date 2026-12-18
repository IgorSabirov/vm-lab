from pathlib import Path
import sys,subprocess,concurrent.futures as cf
root=Path(sys.argv[1]).resolve()
out=root/'stats';out.mkdir(exist_ok=True)
subprocess.run(['g++','-O3','-std=c++17','src/score.cpp','-o',root/'score'],check=True)
def do(f):
 d=f.parent
 if len(sys.argv)>2 and (out/(d.name+'.csv')).exists():return
 subprocess.run([root/'score',d,out/(d.name+'.csv')],check=True)
 print(d.name,'ok',flush=True)
with cf.ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(do,list(root.glob('read*/*/heights.csv'))))
