from pathlib import Path
import sys,subprocess,concurrent.futures as cf,hashlib,json
from inputs import getsets
def rep(old,new):
 global code
 assert code.count(old)==1,old
 code=code.replace(old,new)
base=Path(sys.argv[1]).resolve();dst=Path(sys.argv[2]).resolve();dst.mkdir(exist_ok=True,parents=True)
code=Path('src/full.cpp').read_text()
rep('int type,a,b;u64 hash;', 'int type,a,b;u64 hash; int L,R;')
rep('Node item{type,a,b,h};','Node item{type,a,b,h,type==0?a:v[a].L,type==0?a:(type==3?v[b].R:v[a].R)};')
rep('ofstream events,frames,sums;', 'ofstream events,frames,sums,heights,tokens,profiles;')
rep(' void contact(int t=-1){',Path('src/readout.inc').read_text()+'\n void contact(int t=-1){\n   if(t>=0)observe(t);')
rep(' events.open(',''' heights.open(root+"/heights.csv");tokens.open(root+"/tokens.csv");profiles.open(root+"/profiles.txt");
 heights<<"case,ray,t,N,L2,R2,L0,R0,occupation2,S1,M1,S2,M2\\n";
 tokens<<"case,ray,t,N,lane,splits,ordered,positions\\n";
 events.open(''')
rep('events.flush();','heights.flush();tokens.flush();profiles.flush();assert(heights&&tokens&&profiles);events.flush();')
(dst/'measure.cpp').write_text(code)
subprocess.run(['g++','-std=c++17','-O3',str(dst/'measure.cpp'),'-o',dst/'measure'],check=True)
sets=getsets()
if __import__('os').getenv('NEW_ONLY'):sets={k:v for k,v in sets.items() if k.startswith('more')}
def calc(k):
 folder=dst/k;folder.mkdir(exist_ok=True)
 target=base/k
 (folder/'seeds').write_text('\n'.join(sets[k])+'\n')
 subprocess.run([dst/'measure',folder/'seeds',folder],check=True)
 for f in ['rays.csv','events.csv','frames.csv']:
    subprocess.run(['cmp',folder/f,target/f],check=True)
 print(k,'unchanged',flush=True)
with cf.ThreadPoolExecutor(max_workers=3) as pool:list(pool.map(calc,sorted(sets,key=lambda k:(k!='extend',k!='main1024A',k))))
