"""Canonicalize endpoint-only G1/G2 archives, verify all data and separate compute from publication."""
from pathlib import Path
import sys,os,io,hashlib,json,csv,shutil,time
def sha(b):return hashlib.sha256(b).hexdigest()
def data_files(root):
 for p in sorted(root.glob('Druse*/*')):
  if p.is_dir():
   for f in sorted(p.rglob('*')):
    if f.suffix in ('.npy','.npz') and '.test' not in str(f):yield f
def digest(data):
 import numpy as np
 f=np.load(io.BytesIO(data),allow_pickle=False)
 z={'arr':f}if isinstance(f,np.ndarray) else f
 h=hashlib.sha256()
 for k in sorted(z):
  a=z[k];h.update(json.dumps([k,a.dtype.str,a.shape],separators=(',',':')).encode()+b'\0')
  h.update(a.tobytes())
 return h.hexdigest()
def reference(original,reports):
 import numpy as np
 rows={}
 for p in data_files(original):
  path=str(p.relative_to(original));buf=p.read_bytes();trim=0
  if path.startswith('Druse_906/data/')and path.endswith('.npz'):
   with np.load(p)as d:
    trim=int('j'in d and len(d['j'])==2)
  rows[path]=(sha(buf),digest(buf),len(buf),trim)
 for p in sorted(reports.glob('Druse*/*.html')):
  b=p.read_bytes();rows[str(p.relative_to(reports))]=(sha(b),'-',len(b),0)
 with open('verification/reference.tsv','w')as w:
  for p,(h,a,n,t) in sorted(rows.items()):print(h,a,n,t,p,sep='\t',file=w)
 print(len(rows),'target files')
def spec():
 r={}
 v=Path(__file__).resolve().parent/'verification'
 for line in (v/'reference.tsv').read_text().splitlines()+(v/'supplement.tsv').read_text().splitlines():
  x,y,n,t,p=line.split('\t')
  assert p not in r and '..'not in Path(p).parts and p.startswith('Druse')
  r[p]=(x,y,int(n),int(t))
 return r
def pack(src,dest=None,require_all=False):
 import numpy as np
 bad=[];count=0;repacked=0;missing=[]
 for path,(h,a,n,trim)in spec().items():
  f=src/path
  if not f.is_file():
   missing.append(path);continue
  b=f.read_bytes()
  if trim and sha(b)!=h:
   with np.load(f)as z:
    out=io.BytesIO()
    np.savez(out,**{k:z[k][[0,-1]] if k in ('x','v','j')else z[k] for k in z.files})
    b=out.getvalue()
  if sha(b)!=h:
   if a=='-' or digest(b)!=a:
    print('Mismatch',path,sha(b),h,flush=True);bad.append(path);continue
   repacked+=1
  if dest:
   p=dest/path;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b)
  count+=1
 print('MATCHED',count,'including alternative lossless compression',repacked,'different',len(bad),'missing',len(missing),flush=True)
 if require_all and missing:print(missing[:12]);raise SystemExit(1)
 if bad:raise SystemExit(1)
def verify(src):
 missing=[];bad=[];count=0
 for path,(h,a,n,t)in spec().items():
  p=src/path
  if not p.is_file():missing.append(path)
  elif p.stat().st_size==n and sha(p.read_bytes())==h:count+=1
  elif a!='-' and digest(p.read_bytes())==a:count+=1
  else:bad.append(path)
 print('Verified',count,'missing',len(missing),missing[:6],'mismatch',len(bad),bad[:6])
 if missing or bad:raise SystemExit(1)
if __name__=='__main__':
 mode=sys.argv[1]
 if mode=='reference':reference(Path(sys.argv[2]),Path(sys.argv[3]))
 elif mode=='pack':pack(Path('.'),Path(sys.argv[2]),True)
 elif mode=='check':verify(Path(sys.argv[2]) if len(sys.argv)>2 else Path('.'))
 elif mode=='present':pack(Path('.'))
 else:raise SystemExit(mode)
