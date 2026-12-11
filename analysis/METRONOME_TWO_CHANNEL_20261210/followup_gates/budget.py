from pathlib import Path
import ctypes as ct,subprocess,csv,sys
import numpy as np
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
base=Path(__file__).resolve().parent;out=base/'results'
src=np.load(out/'prepared_orbit.npz')
q,u=src['q'],src['variation'];T,R,f=[float(src[k]) for k in ('T','R','f')]
cols=['storage','drive','esc_A','esc_B','esc_C','susp_x','susp_y','susp_yaw','clock_A','clock_B','clock_C']
refine='--refine' in sys.argv
long_run='--long' in sys.argv or refine
cycles=256 if long_run else 32
grids=(12288,24576) if long_run else (6144,12288,24576)
amps=(.10,.20) if long_run else (.025,.05)
if refine:
    grids=(49152,)
    amps=(.20,)
windows=[(0,32),(0,128),(96,128),(128,192),(192,256)] if long_run else [(0,1),(0,8),(0,32),(16,32)]
rows=[]
with TemporaryDirectory() as tmp:
    soname=str(Path(tmp)/'budget.so')
    subprocess.run(['g++','-std=c++17','-shared','-O3','-fPIC','budget.cpp','-o',soname],cwd=base,check=True)
    lib=ct.CDLL(soname);vec=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
    mat=np.ctypeslib.ndpointer(np.longdouble,flags='C_CONTIGUOUS')
    lib.budget.argtypes=[vec,ct.c_double,ct.c_double,ct.c_double,ct.c_double,ct.c_double,ct.c_int,ct.c_int,mat]
    def run(job):
        grid,amp,phase=job
        a=np.empty((cycles,11),dtype=np.longdouble)
        init=np.ascontiguousarray(q+amp*(np.exp(1j*phase)*u).real)
        lib.budget(init,R/1000,T,f,phase,amp*1e-6,grid,cycles,a)
        return job,a
    jobs=[(g,0.,0.) for g in grids]
    jobs += [(g,amp,np.pi*n/2) for g in grids for amp in amps for n in range(4)]
    with ThreadPoolExecutor(max_workers=4) as pool:records=dict(pool.map(run,jobs))
for grid in grids:
    bg=records[grid,0.,0.]
    for amp in amps:
        mean=sum(records[grid,amp,np.pi*n/2] for n in range(4))/4
        for label,a in [('baseline',bg),('forced',mean),('excess',mean-bg)]:
            for lo,hi in windows:
                pw=(a[hi-1]-(a[lo-1] if lo else 0))/((hi-lo)*T)
                residual=pw[0]-sum(pw[1:5])+sum(pw[5:])
                rows.append(dict(grid=grid,amp_uNm=amp,type=label,from_period=lo,to_period=hi,**dict(zip(cols,pw)),residual=residual))
with (out/('refined_budget_W.csv' if refine else 'long_budget_W.csv' if long_run else 'power_budget_W.csv')).open('w',newline='') as fh:
    w=csv.DictWriter(fh,rows[0]);w.writeheader();w.writerows(rows)
