"""Recompute in a new directory. Never write into the reference tree."""
from datetime import datetime, timezone
from pathlib import Path
import hashlib,json,sys,subprocess,time,os
base=Path(__file__).resolve().parents[1]
out=Path(sys.argv[1]).resolve()
if out==base or base in out.parents: raise SystemExit('Choose an output path outside the frozen package')
out.mkdir(exist_ok=False)
for rel,meta in json.loads((base/'sources.json').read_text())['files'].items():
    data=(base/'inputs'/rel).read_bytes()
    assert hashlib.sha256(data).hexdigest()==meta['sha256']
stages=[('prior','old.sh'),('meter','meter.py'),('curves','curves.py'),('checks','exhaust.py'),('orders','orders.py'),('history','history.py'),('quiet','quiet.py')]
log=[]
for name,file in stages:
    ref=base/'runs'/('02' if name=='history' else '01')/name
    cmd=(['sh'] if file.endswith('.sh') else [sys.executable,'-B'])+[str(base/'code'/file),str(out)]
    start=datetime.now(timezone.utc).isoformat()
    t=time.perf_counter()
    with (out/(name+'.log')).open('wb') as stream:
        x=subprocess.run(cmd,stdout=stream,stderr=subprocess.STDOUT,cwd=out)
    stage={'name':name,'utc':start,'seconds':round(time.perf_counter()-t,5),'exit':x.returncode,'command':('sh' if file.endswith('.sh') else 'python3 -B')+' code/'+file+' <out>'}
    log.append(stage)
    (out/'log.json').write_text(json.dumps(log,indent=2)+'\n')
    x.check_returncode()
    clean=out/name
    different=[]
    def listing(d):return {f.relative_to(d) for f in d.rglob('*') if f.is_file()}
    assert listing(ref)==listing(clean)
    for rel in sorted(listing(ref)):
        if (ref/rel).read_bytes()!=(clean/rel).read_bytes():
            different.append(str(rel))
    stage['files']=len(listing(ref))
    stage['byte_differences']=different
    (out/'log.json').write_text(json.dumps(log,indent=2)+'\n')
    print(name,stage['files'],'files, changed:',different,flush=True)
    if different:raise SystemExit(1)
