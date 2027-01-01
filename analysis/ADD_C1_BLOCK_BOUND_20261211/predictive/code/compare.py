from pathlib import Path
import numpy as np,sys,hashlib
ref=Path(__file__).resolve().parents[1]/'results'
new=Path(sys.argv[1])
sets=lambda d:{p.relative_to(d) for p in d.rglob('*') if p.is_file()}
assert sets(ref)==sets(new),sets(ref)^sets(new)
bad=[]
for k in sorted(sets(ref)):
    if k.suffix=='.npz':
        with np.load(ref/k) as a,np.load(new/k) as b:
            if a.files!=b.files or any(not np.array_equal(a[t],b[t],equal_nan=True) for t in a.files):bad.append(str(k))
    elif (ref/k).read_bytes()!=(new/k).read_bytes():bad.append(str(k))
print('Compared',len(sets(new)),'results. Nonidentical:',bad)
if bad:raise SystemExit(1)
