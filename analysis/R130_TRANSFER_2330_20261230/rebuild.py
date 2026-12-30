"""Clean rebuild from compact sources, never using precomputed destination rows."""
import csv,json,hashlib,os,shutil,subprocess as sp,sys,time,zipfile,tempfile
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
R=Path(__file__).resolve().parent
REPO=R.parents[1]
T='Transfer_2330'
if not __debug__: raise RuntimeError('Run with assertions')
os.environ['PYTHONDONTWRITEBYTECODE']='1'
os.environ.pop('PYTHONOPTIMIZE',None)
rows=list(csv.DictReader((R/'verification/objects.csv').open()))
links=json.loads((R/'ancestry_blobs.json').read_text())['matches']
def check(data,entry):
    if (len(data)!=int(entry['bytes']) or hashlib.sha256(data).hexdigest()!=entry['sha256']
        or hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()!=entry['git_blob']):
        raise ValueError(entry.get('path') or entry['git_path'])
def run(args,cwd,output=None,err=None):
    with (open(output,'wb') if output else open(os.devnull,'wb')) as f, (open(err,'wb') if err else open(os.devnull,'wb')) as g:
        sp.run([str(i)for i in args],cwd=cwd,check=True,stdout=f if output else None,stderr=g if err else None)
def py(script,*args):return [sys.executable,'-B',script,*args]
def pair(work):
    p=work/'PairClock_906'
    shutil.copytree(R/'pair_source',p)
    (p/'input').mkdir()
    for entry in links:
        target=entry['local_member']
        if not target.startswith('PairClock_906/input/'):continue
        b=(REPO/entry['git_path']).read_bytes()
        check(b,entry);(work/target).write_bytes(b)
    # Original commands up to the final diff. SHA-256 replaces comparison with a saved data directory.
    src=(p/'reproduce.sh').read_text()
    assert src.count('diff -qr data "$out"')==1
    driver=src.replace('work=$(mktemp -d)','work="$1"').replace('diff -qr data "$out"','mv "$out" data')
    (p/'regen.sh').write_text(driver)
    run(['bash','regen.sh',work/'engine'],p)
    (p/'regen.sh').unlink()
    run(py('check_manifest.py','verify','.'),p)
    for entry in links:check((work/entry['local_member']).read_bytes(),entry)
    print('20 upstream content matches, including phases, counts and certificates',flush=True)
    run(['/usr/bin/python3','-B',R/'pack.py','pair',work,work/T/'inputs/PairClock_906.zip'],p)
def memory(p):
    run(py(R/'memory_restore/rebuild.py',p/'extras/cases.csv'),p)
    run(py('extras/post.py','extras'),p)
def direct(p,work):
    run(['g++','-O3','-std=c++17','code/direct.cpp','-o',work/'direct'],p)
    assert (p/'blind/direct.cpp').read_bytes()==(p/'code/direct.cpp').read_bytes()
    d=p/'runs/direct';d.mkdir()
    fore=json.loads((p/'forecasts.json').read_text())
    def one(label):
        word=fore.get(label,{}).get('word',label)
        run([work/'direct',word,20,d/label],p,d/(label+'.csv'),d/(label+'.log'))
    with ThreadPoolExecutor(2) as pool:list(pool.map(one,['2330','906','23300000000000','3000000300000000','odd','even','length100']))
    b=p/'blind'
    for k,v in [('2330.csv','fits.csv'),('2330.log','checks.txt'),('2330_forward.csv','run_forward.csv'),('2330_reverse.csv','run_reverse.csv')]:
        shutil.copyfile(d/k,b/v)
    run(['sha256sum','-c','first_phase.sha256'],b)
    run(py('steps.py','run_forward.csv','run_reverse.csv'),b,b/'events.txt')
    for script,log in [('certificate','proof_trace'),('crosscheck','crosscheck'),('odd','odd_trace')]:
        run(py(script+'.py'),b,b/(log+'.txt'))
    # Restore the exact Pandoc markup of the original report independently of the installed version.
    gen=(p/'code/render.py').read_text().split('doc=subprocess.check_output')[0]
    scope={'__file__':str(p/'code/render.py')}
    exec(compile(gen,'render.py','exec'),scope)
    template=(R/'packing/report.in').read_text()
    assert template.count('@@EXACT_DATA@@')==1
    (p/'Transfer_2330.html').write_text(template.replace('@@EXACT_DATA@@',json.dumps(scope['data'],ensure_ascii=False,separators=(',',':'))))
def results(p,work):
    r=p/'runs'
    run(py('growth.py','.'),p/'inputs',work/'growth.log')
    assert (work/'growth.log').read_bytes()==(p/'inputs/growth.txt').read_bytes()
    run(py('code/blocks.py',r),p,work/'order.log')
    for name in ['even','holdout']:
        (r/name).mkdir()
        run(py('code/'+name+'.py',r/name),p,r/(name+'.log'))
    run(py('code/compare.py',r),p)
    for name in ('family','parity','gap_even','orbits'):
        run(py('code/'+name+'.py'),p,r/(name+'.log'))
    for name in ('family','masks'):
        run(py(name+'.py'),p/'two_threes',p/'two_threes'/(name+'.csv'))
    run(['g++','-O3','-std=c++17','code/contacts.cpp','-o',work/'contacts'],p)
    run(py('code/contacts.py',r,work/'contacts'),p)
    run(py('code/measure.py',r),p)
def timed(fn,*args):
    t=time.monotonic()
    fn(*args)
    print(f'{fn.__name__} completed in {time.monotonic()-t:.3f} s',flush=True)
def main(out):
    out.mkdir(parents=True,exist_ok=False)
    with tempfile.TemporaryDirectory()as tmp:
        work=Path(tmp);p=work/T
        for row in rows:
            if row['stage']!='source':continue
            path=row['path'];b=(R/path).read_bytes();check(b,row)
            (work/path).parent.mkdir(parents=True,exist_ok=True)
            (work/path).write_bytes(b)
        print('59 input members. No output files present.',flush=True)
        with ThreadPoolExecutor(3)as pool:
            jobs=[pool.submit(timed,f,*a)for f,a in [(pair,[work]),(memory,[p]),(direct,[p,work])]]
            for job in jobs:job.result()
        timed(results,p,work)
        run(py('check_manifest.py','verify','.'),p)
        run(['/usr/bin/python3','-B',R/'pack.py','transfer',work,out/(T+'.zip')],p)
        for row in rows:
            rel=row['path']
            check((work/rel if rel.startswith(T+'/') else out/(T+'.zip')).read_bytes(),row)
        print('187 files including final archive verified by size, SHA-256 and Git blob',flush=True)
if __name__=='__main__':
    timed(main,Path(sys.argv[1]).resolve())
