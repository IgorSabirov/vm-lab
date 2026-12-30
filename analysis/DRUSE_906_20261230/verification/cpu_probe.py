"""Controlled alternative arithmetic for the G1 preparation only."""
from pathlib import Path
import os,tempfile,subprocess,sys,sysconfig
import numpy as np
root=Path(__file__).resolve().parents[1]/'Druse_906'
env=dict(os.environ,OPENBLAS_CORETYPE='Haswell',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',UCX_TLS='self',HWLOC_COMPONENTS='-linux,stop',HWLOC_SYNTHETIC='core:1 pu:1',NPY_DISABLE_CPU_FEATURES='AVX512F,AVX512CD,AVX512_SKX,AVX512_CNL,AVX512_CLX,AVX512_ICL')
env['LD_LIBRARY_PATH']=os.pathsep.join([str(Path(sys.prefix)/'lib'),str(Path(sysconfig.get_paths()['purelib'])/'lammps'),env.get('LD_LIBRARY_PATH','')])
with tempfile.TemporaryDirectory()as folder:
 states=Path(folder)/'data/states'
 states.mkdir(parents=True)
 subprocess.run([sys.executable,'-B',str(root/'code/grow.py'),'0','m','vac'],cwd=folder,env=env,check=True)
 with np.load(root/'data/states/p0m_vac.npz')as a,np.load(states/'p0m_vac.npz')as b:
  for k in ['x','v']:
   delta=abs(a[k][0]-b[k][0])
   print(k,int(np.count_nonzero(delta)),delta.size,float(delta.max()))
