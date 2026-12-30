"""Verify archived trajectory identities and traces. NumPy only. No force calculation."""
from pathlib import Path
import hashlib
import json
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent

def h(x,v):
    d=hashlib.sha256()
    for t in (x,v):d.update(np.asarray(t,dtype='<f8').tobytes())
    return d.hexdigest()

def verify(key):
    folder=HERE/('packet' if key==0 else 'packet'+str(key))
    ref=json.loads((folder/'summary.json').read_text())
    assert ref['key']==key
    tag=ref['tag']
    q=np.load(ROOT/'data'/(tag.split('-')[0]+'.npz'))
    b=np.load(ROOT/'cases'/(tag+'.npz'));ids=np.load(ROOT/'cases'/(tag+'-ids.npz'))
    g=np.load(ROOT/'growth'/(tag+'_'+str(key)+'.npz'))
    part=np.load(folder/'partition.npz');ix=part['ix']
    assert np.array_equal(ix,ids['ix'])
    assert not np.any(q['born'][ix]==0)
    assert len(ix)==int(g['old'])==ref['fragment']
    assert h(q['x'],q['v'])==ref['g2']
    assert h(q['x'],q['v']*part['sign']+ids['dv'])==h(b['x'][0],b['v'][0])
    rest=np.ones(len(q['x']),bool);rest[ix]=False
    assert h(part['restx'],part['restv'])==h(b['x'][-1,rest],b['v'][-1,rest])
    n=len(ix)
    assert h(g['x'][0,n:],g['v'][0,n:])==ref['bath']
    assert h(g['x'][0,:n],g['v'][0,:n])==h(b['x'][-1,ix]-part['cx'],b['v'][-1,ix]-part['cv'])
    last=np.load(folder/'final.npz')
    assert h(last['x'],last['v'])==h(g['x'][-1],g['v'][-1])
    decoded=json.loads((folder/'decoded.json').read_text())
    assert all(decoded[a]==ref[a] for a in ['g2','bath'])
    nonzero=total=matches=0
    for name,frame in [('growth',g),('fracture',b)]:
        a=np.load(folder/(name+'_fwd.npy'));u=np.load(folder/(name+'_back.npy'))
        assert np.array_equal(a,u[::-1])
        assert len(a)==ref[name]['checks']
        for j,x,v in zip(frame['j'],frame['x'],frame['v']):assert a[j]==h(x,v)
        packet=np.load(folder/(name+'.npz'))
        assert np.array_equal(packet['fac'],frame['thermo'][:,1])
        assert np.sum(packet['steps'])==ref[name]['steps']
        ds=packet['delta'];nonzero+=np.count_nonzero(ds);total+=ds.size;matches+=len(a)
    assert nonzero==ref['nonzero']and total==ref['components']
    assert matches==317
    print(tag,key,matches,'forward/back hashes and every archived state matched')
    return np.load(folder/'fracture_fwd.npy')

if __name__=='__main__':assert np.array_equal(verify(0),verify(2))
