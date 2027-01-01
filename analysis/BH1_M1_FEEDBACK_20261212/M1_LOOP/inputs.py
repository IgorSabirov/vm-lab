from pathlib import Path
import subprocess,sys,concurrent.futures as cf,time,json,platform,hashlib
import numpy as np, scipy
p=Path(sys.argv[1]).resolve();p.mkdir()
src=Path(__file__).resolve().parent
for n in ('drive','plant'):
 subprocess.run(['g++','-O3','-std=c++17',str(src/(n+'.cpp')),'-o',str(p/n)],check=True)
def evolve(t):
 n,tag,k,d,reset=t
 a=[str(p/'drive'),str(p/f'{n}{tag}'),str(n),str(k),str(d),str(reset)]
 st=time.monotonic()
 subprocess.run(a,check=True)
 return dict(command=a,seconds=time.monotonic()-st)
D=5.123994043826306e-6
tasks=[(n,*t) for n in [1024,2048,4096,8192] for t in [('A',0,0,0),('C',.45,D,0),('I',.45,0,0),('Z',.45,D,1)]]
with cf.ThreadPoolExecutor(4) as e:info=list(e.map(evolve,tasks))
(p/'calls.json').write_text(json.dumps(dict(threads=4,python=platform.python_version(),gpp=subprocess.check_output(['g++','--version']).decode().splitlines()[0],numpy=np.__version__,scipy=scipy.__version__,calls=info),indent=2))
for n in (1024,2048,4096,8192):
 for ext in ('events','incident','layers'):
  f=(p/f'{n}C.{ext}').read_bytes();z=(p/f'{n}Z.{ext}').read_bytes()
  assert z==f,ext
 for a,b in [('A','A'),('C','C_fixed'),('I','C_same_launch')]:
  ts=np.loadtxt(p/f'{n}{a}.events')
  ref=np.loadtxt(src/'base/reproduced'/f'{n}_{b}.csv',delimiter=',',skiprows=1)
  assert np.array_equal(ts,ref[:6,:3])
 print(n,'original ticks 1-6 and late reset control OK')
