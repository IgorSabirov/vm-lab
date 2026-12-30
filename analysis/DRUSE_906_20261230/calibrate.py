"""A real G1 with its reference fracture. Does this runner reproduce the archived states?"""
import time,platform,sys,hashlib,json,contextlib,io,subprocess,os
from pathlib import Path
import numpy as np
import scipy
def summarize(p):
 with np.load(p) as f:
  return {f'{key}{j}':hashlib.sha256(f[key][j].tobytes()).hexdigest()for key in ('x','v')for j in [0,-1]}
stage=Path('Druse_906')
tags=['p0m_vac','p0m_vac-break']
if __name__=='__main__':
 if sys.argv[1:] == ['record']:
  Path('verification/calibration.json').write_text(json.dumps({t:summarize(Path('../src_pub/Druse_906/data/states')/(t+'.npz')) for t in tags},indent=2)+'\n')
  sys.exit(0)
 refs=json.loads(Path('verification/calibration.json').read_text())
 print(platform.platform(),sys.version,scipy.__version__,flush=True)
 np.show_runtime()
 dest=Path(sys.argv[1]);dest.mkdir(exist_ok=True,parents=True)
 (dest/'data/states').mkdir(parents=True,exist_ok=True)
 start=time.monotonic()
 subprocess.run([sys.executable,'-B',str((stage/'code/grow.py').resolve()),'0','m','vac'],cwd=dest,check=True)
 report={'seconds':time.monotonic()-start,'sha':os.getenv('GITHUB_SHA'),'results':{}}
 for t in tags:
  a=summarize(dest/'data/states'/(t+'.npz'))
  report['results'][t]={k:(v==refs[t][k])for k,v in a.items()}
 print('CALIBRATION',json.dumps(report),flush=True)
 (dest/'calibration.json').write_text(json.dumps(report,indent=2)+'\n')
 if not all(all(t.values()) for t in report['results'].values()):sys.exit(1)
