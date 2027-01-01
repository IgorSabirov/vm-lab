"""Run the same PRIMAT driver's run() on recomputed histories. One interpreter for all cases."""
import os
os.environ.update(OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")
import argparse,sys,csv,json,hashlib,shutil,time,platform
from datetime import datetime, timezone
from pathlib import Path
from native_primat import run
import primat,numpy,scipy
root=Path(__file__).resolve().parent
def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(path,obj): path.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
def writecsv(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
p=argparse.ArgumentParser()
p.add_argument('fresh',type=Path)
p.add_argument('out',type=Path)
p.add_argument('--case',nargs='+')
p.add_argument('--extra',action='store_true')
p.add_argument('--timeout',type=int,default=0,help='Wait up to this many seconds per case for native LINX .json to appear')
p.add_argument('--export',action='store_true',help='Also create missing native.json beside the incoming files for #266 collect.py')
a=p.parse_args()
plan=json.loads((root/'plan.json').read_text())
src=a.fresh
dest=a.out
dest.mkdir(parents=True,exist_ok=False)
dump(dest/'versions.json',dict(python=sys.version,platform=platform.platform(),numpy=numpy.__version__,scipy=scipy.__version__,primat_file=str(primat.__file__),driver_sha256=digest(root/'native_primat.py'),command=sys.argv))
records=[]
rows=[]
diffs=[]
valid=True
for case in a.case or plan['cases']:
    if a.timeout:
        deadline=time.monotonic()+a.timeout
        while not (src/(case+'.json')).exists():
            if time.monotonic()>deadline: raise TimeoutError(case)
            time.sleep(2)
    f=src/(case+'.csv')
    g=src/(case+'_weak.csv')
    hashes={p.name:digest(p) for p in [f,g]}
    start=datetime.now(timezone.utc).isoformat()
    t=time.monotonic()
    output=run(f,g,case.startswith('radiation_'))
    print(case,output,flush=True)
    records.append(dict(case=case,start_utc=start,seconds=time.monotonic()-t,inputs_sha256=hashes))
    dump(dest/'runs.json',records)
    out=dest/(case+'.native.json')
    dump(out,output)
    if a.export:
        target=src/out.name
        if target.exists():
            assert target.read_bytes()==out.read_bytes(),target
        else:
            tmp=target.with_suffix('.tmp')
            shutil.copyfile(out,tmp)
            tmp.rename(target)
    rows.append(dict(case=case,**output))
    writecsv(dest/'values.csv',rows)
    if a.extra: continue
    ref=json.loads((root/'input'/(case+'.native.json')).read_text())
    for key,v in output.items():
        tol=plan['tolerance_abs'][key]
        diff=abs(v-ref[key])
        valid &= diff<=tol
        diffs.append(dict(case=case,quantity=key,reference=ref[key],new=v,signed=v-ref[key],absolute=diff,relative=diff/abs(ref[key]),tolerance_abs=tol,status='pass' if diff<=tol else 'fail'))
    writecsv(dest/'compare.csv',diffs)
if not valid: raise ArithmeticError('Refer to compare.csv')
