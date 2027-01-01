"""Compare the original input histories against the fresh run at every represented float."""
from pathlib import Path
import csv,hashlib,json
import numpy as np
ref=Path('original/bbn_158kev/histories')
out=Path('results')
report=[]
for lab in ['control_control','pulse_A','pulse_B']:
    file=lab+'.csv'
    x=np.genfromtxt(ref/file,delimiter=',',names=True)
    y=np.genfromtxt(out/file,delimiter=',',names=True)
    assert x.dtype.names==y.dtype.names and x.size==y.size==1025
    digest=lambda p:hashlib.sha256((p/file).read_bytes()).hexdigest()
    item=dict(case=lab,source_sha256=digest(ref),fresh_sha256=digest(out),bytes_equal=digest(ref)==digest(out))
    item['max_abs']={n:float(np.max(np.abs(x[n]-y[n]))) for n in x.dtype.names}
    item['all_inputs_float64_equal']=all(np.array_equal(x[n],y[n]) for n in ['rho_gamma','rho_one_nu','rho_X','rho_dr','p_extra','a','t_s'])
    report.append(item)
(out/'history_comparison.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
if all(i['all_inputs_float64_equal'] for i in report):
    data=Path('archived/bbn.csv').read_bytes()
    assert len(data.splitlines())==37
    (out/'bbn.csv').write_bytes(data)
else:
    raise SystemExit('Use bbn.py with the fresh trajectories before treating the old input grid as identical.')
