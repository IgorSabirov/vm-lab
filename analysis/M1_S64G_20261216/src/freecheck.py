"""Independent G=0 check without enforcing symmetry at the seven ports.

Put all initial S into the dynamically coupled difference field. Route the
motion to the angular equations and the equal/opposite reactions back to the
loaded support, exactly as with gravity on, but remove every Newtonian force.
"""
from pathlib import Path
import tempfile,subprocess,sys,shutil,os
import numpy as np
root=Path(__file__).resolve().parents[1]
with tempfile.TemporaryDirectory() as tmp:
    p=Path(tmp)
    (p/'data').mkdir()
    shutil.copytree(root/'inputs',p/'inputs')
    shutil.copytree(root/'src',p/'src',ignore=shutil.ignore_patterns('*.so','__pycache__'))
    path=p/'src/solver.cpp'
    s=path.read_text()
    for before,after in [('if(g)forces(w.data(),q,t);','/* G=0, keep coupled difference variables */'),
                         ('w.begin()+D);','w.begin()+2*D);'),('v.begin()+D);','v.begin()+2*D);')]:
        assert s.count(before)==1
        s=s.replace(before,after)
    path.write_text(s)
    runner=p/'src/run.py'
    s=runner.read_text().replace('if g:\n','if False:\n') # suppress static gravity precomputation
    runner.write_text(s)
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-ffast-math','-fopenmp','-mprefer-vector-width=512','-shared','-fPIC','solver.cpp','grav.cpp','-l:libfftw3.so.3','-o','step.so'],cwd=p/'src',check=True)
    subprocess.run([sys.executable,'src/run.py','free','--ms','1.25','--sub','6.25'],cwd=p,check=True)
    file=p/'data/free_events.csv'
    target=root/'data/unprojected_events.csv'
    shutil.copy(file,target)
    v=np.loadtxt(file,delimiter=',',skiprows=1)
    print('G=0, unprojected 448 events, maximum numerical residual (s)',max(abs(v[:,3])))
    assert v.shape==(448,6) and max(abs(v[:,3]))<1e-18
