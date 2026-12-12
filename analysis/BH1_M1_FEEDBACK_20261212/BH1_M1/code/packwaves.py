from pathlib import Path
import numpy as np,json,zlib,zipfile,hashlib,sys
p=Path(sys.argv[1]);zname=sys.argv[2]
def digest(x):return hashlib.sha256(x).hexdigest()
di={};seen=set()
with zipfile.ZipFile(zname,'w') as z:
 for f in sorted(p.glob('*.signal')):
    m=np.loadtxt(f,delimiter=',',skiprows=1,dtype='<f8')
    keys=[]
    for i in range(m.shape[1]):
        a=m[:,i].copy().view('uint8').reshape(-1,8).T.tobytes()
        k=digest(a)
        if k not in seen:z.writestr('columns/'+k,zlib.compress(a,5))
        seen.add(k);keys.append(k)
    di[f.name]=dict(columns=keys,csv_sha256=digest(f.read_bytes()),shape=list(m.shape),float_sha256=digest(m.tobytes()))
 z.writestr('index.json',json.dumps(di,indent=2))
 z.write(Path(__file__).with_name('unpack.py'),'unpack.py')
 z.writestr('README.txt','Full saved measurements in float64, lossless after parsing the original CSV. Run python3 unpack.py /path/to/BH1_M1_traces.zip NEW_DIRECTORY to export all, or specify a filename ending in .signal as the last argument. Only Python and numpy required. One row per solver step. Columns: time,theta,v,field,u,far,ufar,Q,tau_feedback. Time in local seconds. See main report for units, assumptions and labels.')
print(len(di),len(seen))
