from pathlib import Path
from hashlib import sha256
import zipfile,io,sys,csv
import numpy as np
P=Path(__file__).resolve().parent
(P/'in').mkdir(exist_ok=True)
hits={r['tag'] for r in csv.DictReader((P/'known_depth.csv').open()) if r['mode']=='all_gt230' and int(r['n'])}
assert len(hits)==9
with zipfile.ZipFile(sys.argv[1]) as z:
 for l in (P/'original.sha256').read_text().splitlines():
    h,p=l.split(); data=z.read(p); assert sha256(data).hexdigest()==h
    tag=p.split('/')[-2]
    with np.load(io.BytesIO(data)) as f:
        v={'v':f['fv']} if tag in hits else {}
        assert np.array_equal(f['x'],f['fx'][f['keep']])
        np.savez_compressed(P/'in'/(tag+'.npz'),x=f['gx'][:len(f['ix'])],y=f['fx'],keep=f['keep'],**v)
