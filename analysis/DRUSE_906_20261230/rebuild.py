"""Rebuild on one compatible CPU in a fresh directory. No Git or remote inputs."""
import argparse,os,shutil,sys,subprocess as sp,sysconfig
from pathlib import Path

def call(folder,*args):
 print('>',*args,flush=True)
 sp.run([sys.executable,'-u',*args],cwd=folder,check=True)

def main():
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('--out',type=Path,required=True,help='new directory outside this package')
 args=ap.parse_args()
 src=Path(__file__).resolve().parent
 out=args.out.resolve()
 if out==src or src in out.parents or out.exists():ap.error('Expected a new directory outside this package')
 out.mkdir(parents=True)
 work=out/'work'
 for row in (src/'verification/source.sha256').read_text().splitlines():
  digest,name=row.split('  ',1)
  import hashlib
  path=src/name
  assert path.resolve().is_relative_to(src) and not Path(name).is_absolute()
  if hashlib.sha256(path.read_bytes()).hexdigest()!=digest:raise ValueError(name)
  (work/name).parent.mkdir(exist_ok=True,parents=True)
  shutil.copyfile(path,work/name)
 os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',UCX_TLS='self',
                  HWLOC_COMPONENTS='-linux,stop',HWLOC_SYNTHETIC='core:1 pu:1',PYTHONDONTWRITEBYTECODE='1')
 if sys.platform=='linux' and 'avx512f' in Path('/proc/cpuinfo').read_text():
  os.environ['OPENBLAS_CORETYPE']='SkylakeX'
 os.environ['LD_LIBRARY_PATH']=os.pathsep.join([str(Path(sys.prefix)/'lib'),str(Path(sysconfig.get_paths()['purelib'])/'lammps'),os.environ.get('LD_LIBRARY_PATH','')])
 call(work,'calibrate.py',str(out/'test'))
 for name in ['seeds','d0','d1','d2','d3','echo','third']+['cycle'+str(k)+s for k in range(4)for s in 'pm']+['analyze']:
  call(work,'parts.py',name)
 call(work,'materialize.py','pack',str(out/'verified'))
 call(work,'materialize.py','check',str(out/'verified'))
 for folder in ['Druse_906','Druse_G3_906','Druse_Cycles_906']:
  shutil.copytree(out/'verified'/folder,work/folder,dirs_exist_ok=True)
 call(work,'check_lineage.py')
 print('Verified files in',out/'verified')
if __name__=='__main__':main()
