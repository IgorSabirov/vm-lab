"""Reproduce the two-control counterexample from the same labelled start."""
import json,sys
from pathlib import Path
sys.path.insert(0,str(Path(sys.argv[1])/'tests'))
from lineage import *
example=json.loads(Path('layer_example.json').read_text())
w=example['orbit']
k=int(example['phase'])
def E(y):
    return sum(bool(a[1] and b[1]) for a,b in y)+sum((o=='J1')-(o=='S1') for o,_,_ in I(y)[1])
def evolution(key):
    m=dict((int(t),word) for t,word in (v.split(':') for v in example[key]['path_preI'].split()))
    x=start(w);out=[];patches=[]
    for h in range(k+72+1):
        updated=Q(L(x,-1),-1)
        if h in m:
            target=m[h]
            assert len(target)==len(updated)
            for i,(a,b) in enumerate(updated):
                for bit,(name,col) in enumerate((a,b)):
                    tgt=(int(target[i],16)>>bit)&5
                    if tgt!=(0,1,4,5)[col]:
                        c,p=locate(x,name)
                        assert p and (c==3)!=(col==3) and tgt==(0,1,4,5)[FREE[c]]
                        patches.append((h,name,p))
                        updated=recolour(updated,name,FREE[c])
            assert word(updated)==target
        x,cmd=I(updated)
        out.append((E(updated),len(x),names(cmd),word(updated),canonical(word(updated))))
    assert len(patches)==int(example[key]['minimum'])
    assert out[k][-1]==out[k+72][-1]
    return out,patches
a,pa=evolution('u');b,pb=evolution('v')
assert [h[:2] for h in a]==[h[:2] for h in b]
assert next(i for i,(x,y) in enumerate(zip(a,b)) if x[2]!=y[2])==k
assert a[k][-1]!=b[k][-1]
print(json.dumps(dict(start=w,patches_u=pa,patches_v=pb,u_k=a[k][:4],v_k=b[k][:4],
  diff_named=[i for i,(x,y) in enumerate(zip(a,b)) if x[2]!=y[2]],first=k),
  indent=2,sort_keys=True))
