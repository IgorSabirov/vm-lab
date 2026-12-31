"""GitHub and local replay tools. All writes go into a new output directory."""
import os,sys,hashlib,time,csv,json,shutil,platform,subprocess,tempfile
from pathlib import Path
from collections import Counter
if not __debug__: raise RuntimeError('No -O')
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
os.environ['PYTHONDONTWRITEBYTECODE']='1'
sys.dont_write_bytecode=True
import numpy as np
D=Path(__file__).resolve().parents[1]
META=json.loads((D/'packages.json').read_text())
A,B,C=[p['package'] for p in META]
workers=int(os.environ.get('WORKERS',4))
py=sys.executable
roots=[str(i)+j for i in range(4) for j in 'mp']
def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def run(*args,cwd=D):
    print('+',*args,flush=True)
    subprocess.run(args,cwd=cwd,check=True)
def write(path,a):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(a,ensure_ascii=False,indent=2)+'\n')
def rows(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))
def records():
    for m in META:
        name=m['package']
        path=D/name/'SHA256SUMS'
        assert sha(path)==m['manifest_sha256']
        expected={loc:h for h,loc in (r.split('  ',1) for r in path.read_text().splitlines())}
        expected['SHA256SUMS']=m['manifest_sha256']
        assert set(expected)==set(m['files'])
        for rel,(kind,size) in m['files'].items():
            p=Path(name)/rel
            assert not p.is_absolute() and '..' not in p.parts
            yield p,kind,size,expected[rel]
def check():
    count=Counter();total=Counter()
    for p,kind,size,h in records():
        count[kind]+=1;total[kind]+=size
        if kind!='rebuild':assert (D/p).stat().st_size==size and sha(D/p)==h,p
    print(dict(count),dict(total),flush=True)
    assert count['rebuild']==2365
    z=rows(D/C/'results/cases.csv')
    assert len(z)==len({tuple(r[k] for k in ('step','setting','root','b','j')) for r in z})==640
    assert all(int(r['Y'])==len(set(r['Yids'].split())) for r in z)
    for s,expected in dict(CS=(0,0),CM=(1,0),CL=(7,1),GS=(0,0),GM=(5,0)).items():
        v=[r for r in z if r['step']=='4' and r['setting']==s]
        assert len(v)==96
        assert tuple(sum(int(r['Y'])>=3 for r in v if r['j'] in a) for a in ('03','12'))==expected
    q=rows(D/B/'results/branches.csv')
    assert len(q)==256
    assert sum(int(r['event']) for r in z)==16
    assert sum(int(r['links'])>=3 for r in z)==14
    print('Reference inventory + S1/S2 controls OK')
def aux(dest,part):
    with tempfile.TemporaryDirectory() as work:
        tmp=Path(work)/A
        shutil.copytree(D/A,tmp)
        if part=='ablate' and 'avx512f' not in Path('/proc/cpuinfo').read_text():
            run(py,D/'tools/portable.py',tmp/'contact/LJfast/md.cpp','--force')
        run(py,D/'tools/base.py',tmp,'--module',part,'--workers',str(workers))
        for p,kind,_,_ in records():
            if kind=='rebuild' and p.parts[:2]==(A,part):
                out=dest/p
                out.parent.mkdir(parents=True,exist_ok=True)
                shutil.copyfile(Path(work)/p,out)
def combine(dest):
    # Reconstruct the exact nested loop order, including ties on a time slice.
    parts=dest/'parts'
    def order(r):
        b=int(r['b']);s=r['setting'];h=int(r.get('step',4))
        return ([(4,4),(2,4),(4,5),(4,6)].index((h,b)),roots.index(r['root']),
                ['CS','CM','CL','GS','GM'].index(s),int(r['j']))
    calc=dest/'recomputed'
    results=calc/'results';results.mkdir(parents=True,exist_ok=True)
    for file,n in [('cases',640),('growth',7040),('orientation',29440),('sites',None),('energy',48),('energy_path',12048),('dry',1056),('history',1056)]:
        data=[]
        for i in range(16):
            path=parts/str(i)/(file+'.csv')
            if path.exists():data.extend(rows(path))
        assert n is None or len(data)==n,(file,len(data),n)
        if data:
            with (results/(file+'.csv')).open('w',newline='') as f:
                w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(sorted(data,key=order))
    # No CSV or coordinates in the checkout may be overwritten by a new run.
    with tempfile.TemporaryDirectory() as w:
        tmp=Path(w)/A;shutil.copytree(D/A,tmp)
        contact=tmp/'contact'
        os.environ.update(S2OUT=str(calc),PYTHONPATH=str(contact))
        if 'avx512f' not in Path('/proc/cpuinfo').read_text():
            run(py,D/'tools/portable.py',contact/'LJfast/md.cpp','--force')
        run('bash','LJfast/build.sh',cwd=contact)
        for sub in ['state','dry','history']:
            (calc/sub).symlink_to(dest/C/sub,target_is_directory=True)
        for script in [('run.py','prep'),('dry.py','--measure'),('counter.py',),('trace.py',),('baseline.py',),('stats.py',),
                       ('validate_raw.py',),('audit.py',),('check_dry.py',),('check_history.py',),('check_energy.py',),('check_counter.py',)]:
            run(py,D/C/script[0],*script[1:],cwd=contact)
        for sub in ['state','dry','history']:(calc/sub).unlink()
        shutil.move(calc/'counter',dest/C/'counter')
        for file in ['growth','orientation','energy_path']:
            target=dest/C/'results'/(file+'.csv')
            target.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(results/target.name,target)
def verify(dest,strict=False):
    allfiles=[];matches=Counter()
    for p,kind,size,h in records():
        if kind!='rebuild':continue
        obs=sha(dest/p)
        matches[p.parts[0]]+=int(h==obs)
        allfiles.append(dict(path=p.as_posix(),sha256=obs,reference=h,exact=h==obs))
    write(dest/'comparison.json',allfiles)
    exact=sum(matches.values())
    print('Reference hashes',dict(matches),'total',exact,'/',len(allfiles))
    write(dest/'status.json',dict(total=len(allfiles),identical=exact,per_package=dict(matches),exact=(exact==len(allfiles))))
    with (dest/'RESTORED.sha256').open('w') as f:
        for x in allfiles:print(x['sha256']+'  '+x['path'],file=f)
    if strict and exact!=len(allfiles):raise ValueError('Different numerical run. See comparison.json')
    return exact==len(allfiles)
def finish(dest):
    combine(dest)
    for p,kind,size,h in records():
        if kind!='rebuild':
            target=dest/p
            target.parent.mkdir(parents=True,exist_ok=True)
            assert not target.exists(),p
            shutil.copyfile(D/p,target)
    ok=verify(dest)
    run(py,D/'tools/s1.py',dest/A,dest/B,'--check-only')
    if ok:
        run('bash','replay.sh','check',cwd=dest/A)
        run('bash','replay.sh','check',cwd=dest/C)
    else:
        print('Recomputed arrays differ. Reference tables remain frozen. See recomputed/results.')
    print('Numerical replay complete. Exact archive contents:',ok)
if __name__=='__main__':
    mode=sys.argv[1]
    check()
    if mode=='check':sys.exit(0)
    out=Path(sys.argv[2]).resolve()
    if mode=='all':
        out.mkdir(parents=True,exist_ok=False)
        for i in range(16):run(py,D/'tools/batch.py',str(i),out)
        for part in ('ablate','renewal','seam','cavity'):aux(out,part)
        finish(out)
    elif mode=='aux':aux(out,sys.argv[3])
    elif mode=='finish':finish(out)
    elif mode=='strict':verify(out,True)
    else:raise SystemExit('check | all OUT | aux OUT MODULE | finish OUT | strict OUT')
