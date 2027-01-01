"""One local cross-check from the best NEW points for each of the six problems.
This uses the response near earlier minima only to propose an extra CLASS solve.
"""
from search import *
def fetch(k):
    f=out/'runs'/k
    d=json.loads((f/'done.json').read_text())
    v=np.load(f/'bins.npy')
    x=np.array(d['x'])
    assert keys(d['case'],x,d['grid'])[2]==k and d['exit']==0
    return x,v
def files(c,labels):
    return [out/s/(c+'_'+m+'.json') for s in labels for m in modes]
def getkeys(c,labels=('primary','secondary')):
    tags={keys(c,x)[2]:'stencil' for x in design(c)}
    for f in files(c,labels):
        t=json.loads(f.read_text())
        assert t['stop']!='active'
        for a in t['steps']:tags.setdefault(a['proposal']['key'],f.parent.name+'_'+t['mode'])
    return tags
def best(c,m,labels=('primary','secondary')):
    tags=getkeys(c,labels)
    score={k:chi(fetch(k)[1],m) for k in tags}
    k=min(score,key=score.get)
    x,v=fetch(k)
    return x,v,tags[k]
def polish(t):
    c,m=t
    if '--wait' in sys.argv:
        while not all(f.is_file() and json.loads(f.read_text())['stop']!='active' for f in files(c,['primary','secondary'])): time.sleep(4)
    x,v,tag=best(c,m)
    J=np.load(base/'data'/(c+'_'+m+'.jac.npz'))['J']
    log('polish',c,m,'starting from',tag,chi(v,m))
    search(c,m,x,v,J,'polish',1)
if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=int(sys.argv[1])) as pool:
        list(pool.map(polish,[(c,m) for c in CASES for m in modes]))
