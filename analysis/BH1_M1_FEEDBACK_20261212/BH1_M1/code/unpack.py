from pathlib import Path
import sys,zlib,json,hashlib,zipfile,numpy as np
def digest(b):return hashlib.sha256(b).hexdigest()
def extract(path,dest=None,which=None):
 with zipfile.ZipFile(path) as z:
    index=json.loads(z.read('index.json'))
    if which: index={which:index[which]}
    if dest:Path(dest).mkdir(exist_ok=False)
    for f,v in index.items():
        assert Path(f).name==f and f.endswith('.signal')
        tmp=[]
        for key in v['columns']:
            b=zlib.decompress(z.read('columns/'+key))
            assert digest(b)==key
            tmp.append(np.frombuffer(b,'uint8').reshape(8,-1).T.copy().view('<f8').ravel())
        x=np.column_stack(tmp)
        assert list(x.shape)==v['shape'] and digest(x.tobytes())==v['float_sha256']
        if dest:
            np.savetxt(Path(dest)/f,x,header='time,theta,v,field,u,far,ufar,Q,tau_feedback',delimiter=',',comments='',fmt='%.16g')
    print('Verified',len(index))
if __name__=='__main__':extract(*sys.argv[1:])
