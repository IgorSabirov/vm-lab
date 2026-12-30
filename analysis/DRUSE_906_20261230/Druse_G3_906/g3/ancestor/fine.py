"""Reproduce V0− B minus, bath 1, from t=0 to t=66, verify hashes and collect dynamics."""
import sys,os,hashlib
from pathlib import Path
sys.path.insert(0,str(Path('..').resolve()))
for directory in (Path('../code'),Path('../../du/code')):
 if directory.exists():sys.path.insert(0,str(directory.resolve()))
os.chdir('..')
from timing import replay,G
os.chdir('ancestor')
from transmission import *
def collect():
 p=Path('..')/G/'raw-042-010-m_1.npz'
 d=np.load(p);stored={int(i):x for i,x in zip(d['j'],d['x'])};rows=[]
 mid=np.load('supplement.npz')
 stored.update({int(i):x for i,x in zip(mid['j'][1:-1],mid['m1'])});assert len(stored)==12
 keep={}
 for j,x in replay(p):
  if j in stored:assert np.array_equal(x,stored[j])
  if j%25==0 or 40<=j<=110:keep[j]=x
  rows.append(dict(step=j,time=round(j*.24,4),checked=int(j in stored),hash=hashlib.sha256(x.tobytes()).hexdigest()))
  if j%25==0:print(j,flush=True)
 wfile('fine_replay.csv',rows)
 np.savez_compressed('fine_x.npz',j=list(keep),x=list(keep.values()))
if __name__=='__main__':collect()
