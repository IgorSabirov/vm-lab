"""One command reproduction in a new directory. Uses only the Python standard library."""
import sys,os,subprocess,shutil,hashlib,json,csv,tempfile,time
from pathlib import Path
from datetime import datetime,timezone
BASE=Path(__file__).resolve().parent
if __name__=='__main__':
    dst=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(tempfile.mkdtemp(prefix='Kiss_check_'))/'results'
    if dst.exists() or BASE in dst.parents:raise SystemExit('Choose a new path outside the package')
    shutil.copytree(BASE,dst,ignore=shutil.ignore_patterns('__pycache__','SHA256SUMS.json'))
    files=['runs/original.log','classic/traces.csv','classic/scan.csv','classic/certificates.csv','classic/family.csv','classic/summary.json','loop/pairs.csv','loop/blocks.csv','identity/addresses.csv']
    files+=sorted(str(f.relative_to(BASE))for f in (BASE/'runs/data').glob('*') if f.is_file())
    for name in files:(dst/name).unlink()
    records=[]
    for cmd in ['source/Hybrid_906.py','classic/experiment.py','identity/identity.py','loop/verify_loop.py','certify.py','contact.py','generate.py']:
        now=time.monotonic()
        row={'command':'python3 -B '+cmd,'utc':datetime.now(timezone.utc).isoformat()}
        p=subprocess.run([sys.executable,'-B',cmd],cwd=dst,capture_output=True)
        if cmd=='source/Hybrid_906.py':(dst/'runs/original.log').write_bytes(p.stdout)
        row.update(seconds=round(time.monotonic()-now,3),code=p.returncode,stdout=p.stdout.decode(),stderr=p.stderr.decode())
        print(row['command'],p.returncode,row['seconds'],flush=True)
        records.append(row)
        (dst/'runs/reproduction.json').write_text(json.dumps(records,ensure_ascii=False,indent=2)+'\n')
        if p.returncode:raise RuntimeError(row)
    with open(dst/'runs/comparison.csv','w')as f:
        tab=csv.writer(f,lineterminator='\n')
        tab.writerow(['file','expected_sha256','observed_sha256','absolute_byte_difference','equal'])
        for name in files:
            x,y=(r.joinpath(name).read_bytes()for r in (BASE,dst))
            tab.writerow([name,hashlib.sha256(x).hexdigest(),hashlib.sha256(y).hexdigest(),abs(len(x)-len(y))+sum(u!=v for u,v in zip(x,y)),int(x==y)])
            if x!=y:raise RuntimeError(name)
    print(len(files),'files identical,',dst)
