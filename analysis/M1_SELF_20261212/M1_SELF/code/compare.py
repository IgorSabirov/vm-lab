from pathlib import Path
import numpy as np,json,sys
dest=Path.cwd()
src=Path(sys.argv[1])
count=0;arr=0
for folder in ['data','guard/data','refined/data','results','freeze']:
    for path in sorted((src/folder).glob('*.npz')):
        with np.load(path) as a,np.load(dest/folder/path.name) as b:
            assert sorted(a.files)==sorted(b.files)
            for k in a.files:
                if a[k].dtype.kind in ('U','S'):assert np.array_equal(a[k],b[k])
                else:np.testing.assert_allclose(a[k],b[k],atol=2e-13,rtol=1e-12,equal_nan=True,err_msg=path.name+' '+k)
                arr+=1
        count+=1
print(count,'array archives matched,',arr,'arrays')
for f in ['freeze/rules.json','refined/freeze/rules.json','results/guard_A.csv','results/guard_B.csv','results/guard_bounds.csv','results/guard_convergence.csv','results/rank_certificate.json','results/phase.json','results/scores.json']:
    assert (src/f).read_bytes()==(dest/f).read_bytes(),f
    print('byte match',f)
