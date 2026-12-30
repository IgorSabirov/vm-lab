"""Changing the length unit of the platform readout, holding the video fixed."""
import os
import sys
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS'] = os.environ['OMP_NUM_THREADS'] = '1'
sys.dont_write_bytecode = True
os.chdir(Path(__file__).resolve().parent)
import numpy as np
import rhythm
ends, z, b, f, *_ = rhythm.fit('w', 3)
D, d, _ = rhythm.channels(z, b, f)
k, J, _, _, weights, _ = next(row for row in rhythm.predict(ends, z, b, f) if ends[row[0]] == 90)
y = d[J+1].ravel()
X = D[J,:,:5].reshape(-1, 5)
if X.shape != (460,5) or np.linalg.matrix_rank(X) != 5 or J[-1]+2 != k:
    raise ValueError("unexpected calibration")
print('scale,rank,a,b,c,p,q,kappa,max_change_fitted_degrees')
for scale in (.01, 1., 100.):
    xs = X * np.array([1,1,1,scale,scale])
    w, _, rank, _ = np.linalg.lstsq(xs, y, rcond=None)
    err = np.abs(xs @ w - X @ weights['both'][:5]).max()
    if rank != 5 or err > 1e-8 or abs(w[1] - weights['both'][1]) > 1e-8:
        raise ValueError("unexpected scale sensitivity")
    print(','.join([str(scale), str(rank), *[f'{a:.12g}' for a in w],
                    f'{w[1]*np.pi/180*20/19:.12g}', f'{err:.3e}']))
