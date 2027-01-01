"""Reproduce #266 PRIMAT small with the supplied fixed histories and weak rates."""
import argparse, csv, hashlib, json, os, shutil, subprocess, sys, time
from datetime import datetime, timezone
from pathlib import Path
os.environ.update(OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")
root=Path(__file__).resolve().parent
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(path,obj):
    path.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
def writecsv(path, rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
parser=argparse.ArgumentParser()
parser.add_argument('out',type=Path)
parser.add_argument('--fresh',type=Path)
parser.add_argument('--case',nargs='+')
parser.add_argument('--refine',action='store_true')
parser.add_argument('--extra',action='store_true',help='Model variant for which a published reference does not apply')
args=parser.parse_args()
plan=json.loads((root/'plan.json').read_text())
inputs=json.loads((root/'source.json').read_text())
orig=root/'input'
src=args.fresh or orig
tags=args.case or plan['cases']
dest=args.out.resolve()
dest.mkdir(parents=True,exist_ok=False)
for item in inputs['sources']:
    p=root/item['path']
    b=p.read_bytes()
    assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==item['git_blob'],p
import numpy,scipy,primat
dump(dest/'versions.json',dict(python=sys.version,numpy=numpy.__version__,scipy=scipy.__version__,primat_file=str(primat.__file__),primat_sha=inputs['primat']))
records=[]
rows=[]
diffs=[]
invalid=[]
for n in ([1000,2000,4000] if args.refine else [1000]):
    run=dest/f'grid_{n}'
    run.mkdir()
    driver=root/'native_primat.py'
    if n!=1000:
        code=driver.read_text()
        old='dict(network="small",'
        assert code.count(old)==1
        driver=run/'refined_primat.py'
        driver.write_text(code.replace(old,old+f'rate_grid_npts={n},'))
    for case in tags:
        if n!=1000 and case not in plan['cases'][:3]: continue
        files=[case+'.csv',case+'_weak.csv']
        sha={}
        for f in files:
            sha[f]=digest(src/f)
            shutil.copyfile(src/f,run/f)
        cmd=[sys.executable,str(driver),*files]
        if case.startswith('radiation_'): cmd+=['--radiation-x']
        t0=time.monotonic()
        start=datetime.now(timezone.utc).isoformat()
        cp=subprocess.run(cmd,cwd=run,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        (run/(case+'.log')).write_bytes(cp.stdout)
        record=dict(case=case,n=n,command=cmd,cwd=str(run),start_utc=start,seconds=time.monotonic()-t0,exit_code=cp.returncode,inputs_sha256=sha)
        records.append(record)
        dump(dest/'runs.json',records)
        cp.check_returncode()
        for f in files: (run/f).unlink()
        output=json.loads((run/(case+'.native.json')).read_text())
        print(case,n,output,flush=True)
        rows.append(dict(case=case,rate_grid_npts=n,**output))
        if args.extra: continue
        ref=json.loads((orig/(case+'.native.json')).read_text())
        for key,v in output.items():
            tol=plan['tolerance_abs'][key]
            diff=abs(v-ref[key])
            if n!=1000: status='refinement'
            elif diff<=tol: status='pass'
            else:
                status='fail'
                invalid.append((case,n,key))
            diffs.append(dict(case=case,grid=n,quantity=key,reference=ref[key],new=v,signed=v-ref[key],absolute=diff,relative=diff/abs(ref[key]),tolerance_abs=tol if n==1000 else '',status=status))
writecsv(dest/'values.csv',rows)
if diffs: writecsv(dest/'compare.csv',diffs)
if invalid: raise RuntimeError(invalid)
