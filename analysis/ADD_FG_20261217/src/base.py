import sys,os,hashlib,json,zipfile,subprocess,concurrent.futures as cf
from pathlib import Path
from inputs import getsets
dst=Path(sys.argv[1]).resolve();dst.mkdir(exist_ok=True,parents=True)
binary=dst/'ring'
subprocess.run(['g++','-O3','-std=c++17','src/full.cpp','-o',str(binary)],check=True)
sets=getsets()
if __import__('os').getenv('NEW_ONLY'):sets={k:v for k,v in sets.items() if k.startswith('more')}
def sha(file):
 with open(file,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def calc(key):
 d=dst/key;d.mkdir(exist_ok=True)
 (d/'seeds').write_text('\n'.join(sets[key])+'\n')
 subprocess.run([binary,d/'seeds',d],check=True)
 data={n:sha(d/n) for n in ('events.csv','frames.csv','rays.csv')}
 if len(sys.argv)>2 and key!='extend' and not key.startswith('more'):
    with zipfile.ZipFile(sys.argv[2]) as z:
        for n,v in data.items():
            path='ADD_orbit/'+('extra' if key=='extra' else 'run/'+key)+'/'+n
            assert hashlib.sha256(z.read(path)).hexdigest()==v,(key,n)
 print(key,'ok',flush=True)
 return key,data
with cf.ThreadPoolExecutor(max_workers=3) as pool:results=dict(pool.map(calc,sorted(sets,key=lambda k:(k!='extend',k))))
(dst/('new.json' if __import__('os').getenv('NEW_ONLY') else 'original.json')).write_text(json.dumps(results,indent=2,sort_keys=True)+'\n')
