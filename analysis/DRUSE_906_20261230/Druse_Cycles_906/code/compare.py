"""Compare two sets of LAMMPS endpoints. Timestamps inside NPZ files are ignored."""
from pathlib import Path
import numpy as np,sys
ref=Path(sys.argv[1]);other=Path(sys.argv[2])
for sub in ('data','probes','refine'):
    paths=lambda root: {p.relative_to(root) for p in (root/sub).rglob('*.npz')}
    assert paths(ref)==paths(other)
    failed=[]
    for p in sorted(paths(ref)):
        with np.load(ref/p) as a,np.load(other/p) as b:
            assert sorted(a.files)==sorted(b.files),p
            for k in a.files:
                u,v=a[k],b[k]
                if not (u.shape==v.shape and u.dtype==v.dtype and u.tobytes()==v.tobytes()):failed.append((str(p),k))
    print(sub,len(paths(ref)),len(failed),'different arrays')
    if failed:print(failed[:15]);sys.exit(1)
