"""No change to thermostat, neighbour updates or forces. Add an output buffer for x after every drift."""
from pathlib import Path
import numpy as np,sys,ctypes as ct,subprocess,os,hashlib,csv,json
from concurrent.futures import ProcessPoolExecutor
D=Path(os.environ.get('LINEAGE_TMP','/tmp/lin906'))
D.mkdir(exist_ok=True)
def build():
    f=Path('LJfast/md.cpp').read_text()
    x='double*vs,double*th)'
    assert x in f
    f=f.replace(x,'double*vs,double*th,double*micro)').replace('if(!a.drift(v.data(),dt))return 2;','if(!a.drift(v.data(),dt))return 2;\n      for(int u=0;u<n;u++){*micro++=a.x[u];*micro++=a.y[u];*micro++=a.z[u];}')
    (D/'dense.cpp').write_text(f)
    subprocess.run(['g++','-O3','-std=c++17','-march=native','-ffp-contract=off','-fno-math-errno','-shared','-fPIC',str(D/'dense.cpp'),'-o',str(D/'dense.so')],check=True)
def run(h):
    f=np.load('inputs/H%d.npz'%h);x=f['x'][0];v=f['v'][0]
    i,d,p=ct.c_int,ct.c_double,np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    lib=ct.CDLL(str(D/'dense.so'));lib.run_lj.argtypes=[i,p,p,d,i,i,i,i,d,d,p,p,p,p];lib.run_lj.restype=i
    X=np.empty_like(f['x']);V=np.empty_like(X);th=np.empty((100,7))
    Y=np.lib.format.open_memmap(D/('H%d.npy'%h),'w+',dtype='float64',shape=(12001,1450,3))
    Y[0]=x
    assert lib.run_lj(len(x),x,v,.002,120,100,5,75,.215,.62,X,V,th,Y[1:])==0
    assert np.array_equal(Y[::600],X) and np.array_equal(X,f['x']) and np.array_equal(V[[0,-1]],f['v']) and np.array_equal(th,f['th'])
    Y.flush()
    print(h,hashlib.sha256(memoryview(Y)).hexdigest(),flush=True)
if __name__=='__main__':
    build()
    with ProcessPoolExecutor(2) as p:list(p.map(run,[8,9]))
