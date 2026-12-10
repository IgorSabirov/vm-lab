"""Small independent spectral comparison and orbital rephasing check."""
import numpy as np
from pd_model import make_lattice
from audit import write_csv

n=7
h, sites, _ = make_lattice(n,'full')
diagonal=1-2*(sites[:,2]==2)
matrix=h.toarray()
spec=np.linalg.eigvalsh(matrix)
scalar_spec=np.linalg.eigvalsh(make_lattice(n,'scalar')[0].toarray())
gauged=np.linalg.eigvalsh(diagonal[:,None]*matrix*diagonal[None,:])
write_csv('pd_check.csv',[dict(n=n,max_sorted_delta_scalar_full=np.max(abs(spec-scalar_spec)),
                               max_sorted_delta_rephasing=np.max(abs(spec-gauged)))])
