"""Run in a new clean directory. Python 3.10+, g++ C++17, no third-party modules."""
from pathlib import Path
import sys,time,datetime,json,hashlib,shutil,tempfile,subprocess,os,csv
from concurrent.futures import ThreadPoolExecutor
root=Path(__file__).resolve().parent
def main():
    if not __debug__:raise ValueError('run without -O')
    dst=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(tempfile.mkdtemp(prefix='Signal906_'))/'repeat'
    if dst.exists()or root in dst.parents:raise ValueError('choose a new directory outside source')
    shutil.copytree(root,dst,ignore=shutil.ignore_patterns('runs','SHA256SUMS.json','__pycache__'))
    log=dst/'runs';log.mkdir()
    data=sorted(str(p.relative_to(root)) for p in dst_source_files())
    for p in data:(dst/p).unlink()
    def compute(cmd,out=None):
        now=time.monotonic()
        info={'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'command':cmd,'file':out}
        proc=subprocess.run(cmd,cwd=dst,capture_output=True)
        info.update(returncode=proc.returncode,seconds=round(time.monotonic()-now,3),stderr=proc.stderr.decode())
        if out:(dst/out).write_bytes(proc.stdout)
        else:info['stdout']=proc.stdout.decode()
        print(cmd[-1],info['returncode'],info['seconds'],flush=True)
        if proc.returncode:raise RuntimeError(info)
        return info
    def group(x):
        if x!='wide':return [compute([sys.executable,'-B',x])]
        rr=[compute(['g++','-O3','-std=c++17','sparse.cpp','-o','relax_tmp']),compute(['./relax_tmp'],'data/sparse.csv')]
        (dst/'relax_tmp').unlink()
        return rr
    with ThreadPoolExecutor(max_workers=6)as pool:
        runs=[r for g in pool.map(group,['scan/run.py','wide','basic.py','growth/proof.py','local/cone.py']) for r in g]
    runs+=group('audit.py')+group('legacy.py')
    (log/'reproduction.json').write_text(json.dumps(runs,indent=2,ensure_ascii=False)+'\n')
    fail=[]
    with (log/'comparison.csv').open('w')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(['file','expected_sha256','actual_sha256','byte_identical'])
        for filename in data:
            b,c=((p/filename).read_bytes() for p in (root,dst))
            w.writerow([filename,hashlib.sha256(b).hexdigest(),hashlib.sha256(c).hexdigest(),int(b==c)])
            if b!=c:fail.append(filename)
    if fail:raise ValueError(fail)
    print('identical files',len(data),dst)
def dst_source_files():
    for d in ['scan','growth','local','data']:
        yield from (x for x in (root/d).glob('*.csv*')if x.name!='reference.csv')
if __name__=='__main__':main()
