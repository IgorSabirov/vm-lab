from sim import *
from collections import Counter
import json
from hashlib import sha256
from pathlib import Path
def word(t):
    cap=t[0,8]
    return json.dumps(code([x[x<=cap+1e-10] for x in t]),separators=(',',':'))
dest=Path(sys.argv[1])
d=np.load(dest/'run_15.625.npz')
W=[set(word(i) for i in d['times'][:,b]) for b in (0,1)]
assert W[0].isdisjoint(W[1])
table={z:j for j in range(2) for z in sorted(W[j])}
strtab=json.dumps(table,sort_keys=True)
if sys.argv[2]=='freeze':
    Path('dictionary.json').write_text(strtab)
    sys.exit(0)
assert strtab==Path('dictionary.json').read_text()
for hs in ('31.25','15.625'):
    vs=(speeds[1:]+speeds[:-1])/2
    with ThreadPoolExecutor(6) as pool:
        r=list(pool.map(line,[(s,x,float(hs)*1e-6,9) for s in vs for x in (-.001,.001)]))
    init,pre,raw,y,t,st=map(np.array,zip(*r))
    np.savez_compressed(dest/('holdout_'+hs+'.npz'),init=init,pre=pre,raw=raw,y=y,times=t,states=st)
    assert np.max(abs(raw-y))<2e-11
    assert all(code([x[np.isfinite(x)] for x in row])==((100,200,300),)+((112,222),)*3+((101,201),)*3 for row in pre)
    u=[[word(z) for z in t[:,b]] for b in (0,1)]
    preds=[dict(row=i,branch=b,prediction=table.get(w,-1),word=w) for b in (0,1) for i,w in enumerate(u[b])]
    counts=Counter('correct' if x['branch']==x['prediction'] else ('missing' if x['prediction']==-1 else 'wrong') for x in preds)
    print(hs,counts,len(set(u[0])&set(u[1])))
    (dest/('test_'+hs+'.json')).write_text(json.dumps(dict(counts=counts,intersection=len(set(u[0])&set(u[1])),rows=preds),indent=1))
