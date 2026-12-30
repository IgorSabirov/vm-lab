"""Create a clean working copy, recompute all data, compare every byte."""
import csv,sys,shutil,hashlib,json,subprocess,tempfile,time,os
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
from pathlib import Path
base=Path(__file__).resolve().parent
def fingerprint(b):return hashlib.sha256(b).hexdigest()
def work(dst):
    if dst.exists() or base in dst.parents:raise ValueError('Choose a new path outside this tree')
    shutil.copytree(base,dst,ignore=shutil.ignore_patterns('runs','SHA256SUMS.json','__pycache__'))
    log=dst/'runs';log.mkdir()
    files=sorted(str(f.relative_to(base))for sub in ('blocks','growth','data','laws','extend','rulecontrol')for f in (base/sub).glob('*.csv'))+['laws/summary.json','growth/model.json','REPORT.html']
    for f in files:(dst/f).unlink()
    def run(cmd,output=None,inp=None):
        start=time.monotonic()
        record=dict(utc=datetime.now(timezone.utc).isoformat(),command=cmd,output=output,input=inp)
        p=subprocess.run(cmd,cwd=dst,input=(dst/inp).read_bytes()if inp else None,capture_output=True)
        record.update(returncode=p.returncode,seconds=round(time.monotonic()-start,3),stderr=p.stderr.decode())
        if output:(dst/output).write_bytes(p.stdout)
        else:record.update(stdout=p.stdout.decode())
        print(cmd[-1],p.returncode,record['seconds'],flush=True)
        if p.returncode:raise RuntimeError(record)
        return record
    def group(tasks):
        rr=[]
        for task in tasks:
            if isinstance(task,str):rr.append(run([sys.executable,'-B',task]))
            else:
                src,target,*stdin=task
                exe='./'+Path(src).stem+'_temporary'
                rr.append(run([os.environ.get('CXX','c++'),'-std=c++17','-O3',src,'-o',exe]))
                rr.append(run([exe],target,*stdin))
                (dst/exe).unlink()
        return rr
    groups=[[('longer.cpp','data/longer.csv')],['blocks/check.py'],[('blocks/search.cpp','blocks/reentry.csv')],['laws/lcheck.py','laws/blind.py'],
            ['growth/growth.py'],[('snapshot.cpp','data/snapshots.csv'),'memory.py',('background.cpp','data/background.csv','data/readout.csv'),'echo.py','routes.py'],
            [('extend/verify.cpp','extend/extend.csv')],[('rulecontrol/control.cpp','rulecontrol/control.csv'),'rulecontrol/check.py',('rulecontrol/window.cpp','rulecontrol/window.csv')]]
    with ThreadPoolExecutor(max_workers=5)as pool:record=[c for g in pool.map(group,groups)for c in g]
    record.extend(group(['validate.py','render.py']))
    (log/'reproduction.json').write_text(json.dumps(record,indent=2,ensure_ascii=False)+'\n')
    fail=[]
    with (log/'comparison.csv').open('w')as stream:
        w=csv.writer(stream,lineterminator='\n');w.writerow(['file','expected_sha256','observed_sha256','differing_bytes','equal'])
        for f in files:
            a,b=[(folder/f).read_bytes()for folder in (base,dst)]
            w.writerow([f,fingerprint(a),fingerprint(b),abs(len(a)-len(b))+sum(x!=y for x,y in zip(a,b)),int(a==b)])
            if a!=b:fail.append(f)
    if fail:raise ValueError(fail)
    print(len(files),'files identical.',dst)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Remove -O')
    work(Path(sys.argv[1]).resolve()if len(sys.argv)>1 else Path(tempfile.mkdtemp(prefix='Model906_'))/'out')
