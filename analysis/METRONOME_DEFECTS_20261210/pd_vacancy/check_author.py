"""Optional cross-check of our real-space matrix against a checksum-pinned authors' notebook."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from model import make_lattice

def check(path):
    raw=Path(path).read_bytes()
    if hashlib.md5(raw).hexdigest()!='563fef01e6988a61e6c61e26bca96b4e':
        raise ValueError('Not the documented Zenodo v1 notebook.')
    cells=json.loads(raw)['cells']
    env={'np':np,'orbs':np.array([[0.,0.],[.5,.5],[.5,.5]])}
    # These three cells contain matrix definitions, couplings and the finite-matrix builder.
    for i in [3,5,9]:
        src=''.join(cells[i]['source']).replace("dtype='complex_'","dtype=complex")
        exec(compile(src,'Zenodo model definitions','exec'),env)
    for n in (5,9):
        mid=n//2
        for variant in ('clean','bare','scalar','full'):
            h,_,keep=make_lattice(n,variant)
            remove=[] if variant=='clean' else [(mid,mid,1),(mid,mid,2)]
            mat=env['generateFiniteHamiltonian']([0.,0.],remove,env['Hterms3x3'],n,n,True,True,env['orbs'],
                                                   onsite=.25 if variant in ('scalar','full') else 0.,
                                                   sigmay=1. if variant=='full' else 0.)
            err=np.max(abs(mat[np.ix_(keep,keep)]-h.toarray()))
            assert err==0
            print(f'{n} {variant} max_abs_difference {err:g}')
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('notebook'); check(a.parse_args().notebook)
