from pathlib import Path
import sys,subprocess,datetime,time,hashlib,json,csv
import numpy as np
base=Path(__file__).resolve().parents[1]
dest=Path(sys.argv[1]).resolve()
if base in dest.parents or dest==base:raise ValueError('New external directory needed')
dest.mkdir()
out=dest/'results';out.mkdir()
for k,v in json.loads((base/'sources.json').read_text())['files'].items():
    raw=(base/'inputs'/k).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==v['sha256'] and len(raw)==v['size']
runs=[]
for s in ['rings','memory','quantum','m1','local_m1','extra']:
    start=time.monotonic()
    date=datetime.datetime.now(datetime.timezone.utc).isoformat()
    with (dest/(s+'.log')).open('wb') as f:
        z=subprocess.run([sys.executable,'-B',str(base/'code'/(s+'.py')),str(out)],stdout=f,stderr=subprocess.STDOUT,cwd=dest)
    runs.append(dict(script=s,start=date,elapsed=time.monotonic()-start,exit=z.returncode))
    (dest/'timings.json').write_text(json.dumps(runs,indent=2))
    z.check_returncode()
    print(s,"ok",flush=True)
ref=base/'results'
assert sorted(i.name for i in ref.iterdir())==sorted(i.name for i in out.iterdir())
with (dest/'compare.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['file','byte_equal','exact_array_values'])
    for x in sorted(out.iterdir()):
        y=ref/x.name
        equal=x.read_bytes()==y.read_bytes()
        same=None
        if x.suffix=='.npz':
            with np.load(x) as a,np.load(y) as b:
                same=set(a.files)==set(b.files) and all(np.array_equal(a[k],b[k]) for k in a.files)
        w.writerow([x.name,equal,same])
        assert equal or same,x
print('checked',len(list(out.iterdir())))
