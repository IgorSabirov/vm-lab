"""Recompute all data in an empty working directory and compare exact bytes."""
import argparse, concurrent.futures as cf, csv, hashlib, json, os, platform
import shutil, subprocess, sys, tempfile, time
from pathlib import Path
BASE=Path(__file__).resolve().parent
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--log',type=Path,help='optional directory for fresh logs, outside the verified tree')
    ap.add_argument('--threads',type=int,default=4)
    a=ap.parse_args()
    if a.threads<1 or not __debug__:raise ValueError('positive threads and enabled assertions required')
    check=json.loads((BASE/'sources.json').read_text())
    for f,h in check['inputs'].items():assert sha(BASE/f)==h,f
    clock=time.monotonic()
    with tempfile.TemporaryDirectory() as name:
        tmp=Path(name)
        for f in ['native.cpp','patch.py','tests.py','tables.py','control/trace.py',*check['inputs']]:
            (tmp/f).parent.mkdir(exist_ok=True,parents=True)
            shutil.copyfile(BASE/f,tmp/f)
        (tmp/'results').mkdir()
        env=dict(os.environ,OMP_NUM_THREADS=str(a.threads),PYTHONDONTWRITEBYTECODE='1')
        env.pop('PYTHONOPTIMIZE',None)
        def call(args,data=None):
            return subprocess.run(args,cwd=tmp,input=data,env=env,stdout=subprocess.PIPE,check=True).stdout
        def py(script,data=None):return call([sys.executable,'-B',script],data).decode()
        def census():
            call(['g++','-std=c++17','-O3','-fopenmp','native.cpp','-o','scan'])
            return b''.join(call(['./scan',str(d)])for d in range(2,9))
        logs={}
        with cf.ThreadPoolExecutor(3) as pool:
            patch=pool.submit(py,'patch.py')
            nums=pool.submit(census)
            print('Named trajectories',flush=True)
            logs['control']=py('control/trace.py')
            cases=pool.submit(py,'tests.py')
            logs['census']=py('tables.py',nums.result())
            print('Census complete',flush=True)
            logs['cases']=cases.result()
            logs['patch']=patch.result()
        def files(p):return {x.relative_to(p).as_posix() for s in ('control','results')for x in (p/s).glob('*.csv')}
        expect=files(BASE)
        assert files(tmp)==expect and len(expect)==14
        rows=[]
        for f in sorted(expect):
            ref=sha(BASE/f);new=sha(tmp/f)
            assert ref==new,f
            rows.append([f,len((tmp/f).read_bytes().splitlines())-1,ref,new,'OK'])
        info=dict(python=platform.python_version(),compiler=call(['g++','--version']).decode().splitlines()[0],
                  threads=a.threads,elapsed_seconds=round(time.monotonic()-clock,2),results=logs,
                  exact_csv_matches=len(rows),source_sha256={f:sha(tmp/f)for f in ['native.cpp','patch.py','tables.py','tests.py','control/trace.py']})
        if a.log:
            a.log.mkdir(exist_ok=True,parents=True)
            (a.log/'reproduction.json').write_text(json.dumps(info,ensure_ascii=False,indent=2)+'\n')
            with (a.log/'comparison.csv').open('w',newline='') as out:
                w=csv.writer(out,lineterminator='\n');w.writerow(['path','data_rows','reference','recomputed','status']);w.writerows(rows)
        print(len(rows),'exact CSV matches in',info['elapsed_seconds'],'seconds.')
if __name__=='__main__':main()
