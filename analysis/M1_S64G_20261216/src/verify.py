"""Read-only acceptance checks on the numerical products."""
import csv, json, numpy as np
from analyze import data,root,events,delta,read,rms,diff
s=json.loads((data/'summary.json').read_text())
assert len(list(csv.DictReader((root/'M1_S64G.csv').open())))==448
assert s['max_zero_fs']==0
assert s['start_abs_error_fs']<.01
assert s['peak']['cycle']==54 and s['peak']['meter']==4
assert abs(s['peak']['signed_fs']-59.34243)<.01
assert np.max(abs(delta('unprojected')))<.001
assert s['grid_max_fs']<.05
d=delta('physical')
assert np.max(abs(d[-1]-np.array([-8.2321,-29.3012,4.5422,43.5886,36.2250,54.8907,32.9315])))<.01
assert np.max(abs(diff(d).sum(axis=0)-d[-1]))<1e-10
assert s['sampled_max_cross_fraction']<1e-7
print('OK. 7 x 64 positive crossings per series. Secondary checks use observed values for regression.')
