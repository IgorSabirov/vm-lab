"""One map f(x,K_left-K_right) with arbitrary outputs on the full alphabet.
Necessary conditions use only singleton, 300, 033 and four types of triples.
All surviving tables preserve M,H,Xi,Pi on every ring by the local identities.
"""
from pathlib import Path
import itertools,json,sys
home=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(home/'charges'))
from classify import counts,parity,Q,hit,cat
if not __debug__: raise RuntimeError("Enable assertions")
X=range(16)
def canon(w):
    m,c,r,h=counts(w)
    return (m,h,c-r,parity(w))
def sensor(w,i):
    return cat(w[i-1])-cat(w[(i+1)%len(w)])
opts={}
for x in X:
    opts[0,x]=[y for y in X if canon((x,))==canon((y,))]
assert opts[0,0]==[0] and opts[0,3]==[3]
for triple,cells in [((3,0,0),0),((0,3,3),3)]:
    possibilities=[]
    for a,b in itertools.product(X,repeat=2):
        v=tuple({1:a,-1:b,0:x}[sensor(triple,i)] for i,x in enumerate(triple))
        if canon(Q(v))==canon(triple):possibilities.append((a,b))
    assert possibilities==[(cells,cells)]
    opts[1,cells]=opts[-1,cells]=[cells]
# The two flanks are 0 and/or 3. Their outputs have been fixed for all signs.
for x in X:
    for l,r in itertools.product((0,3),repeat=2):
        d=cat(l)-cat(r)
        opts[d,x]=[y for y in opts.get((d,x),X) if canon(Q((l,y,r)))==canon((l,x,r))]
for (s,x),ys in opts.items():
    expected=[7,11] if x in (7,11) else [hit.get((x,s),x)]
    assert ys==expected,(s,x,ys)
assert len(opts)==48
def summary(t):
    return {'inputs':'0123456789ABCDEF',**{str(s):[''.join('%X'%y for y in t[s,x]) for x in X] for s in (-1,0,1)}}
def enumerate_tables():
    out=[]
    for vals in itertools.product(*(opts[k] for k in sorted(opts))):
        f=dict(zip(sorted(opts),vals))
        assert all(cat(x)==cat(f[s,x]) for s,x in opts)
        perm=all(len({f[s,x] for x in X})==16 for s in (-1,0,1))
        cancellative=all(f[1,f[-1,x]]==f[-1,f[1,x]]==x and f[0,x]==x for x in X)
        original=all(f[s,x]==hit.get((x,s),x) for s,x in opts)
        out.append(dict(images_7B=['%X%X'%(f[s,7],f[s,11]) for s in (-1,0,1)],bijective=perm,opposite_and_quiet=cancellative,original=original))
    return out
tables=enumerate_tables()
stats={'all':len(tables),**{k:sum(row[k] for row in tables) for k in ('bijective','opposite_and_quiet','original')}}
assert list(stats.values())==[64,8,2,1]
print(json.dumps(dict(free_choices='16^48',outputs=summary(opts),counts=stats,signs=[-1,0,1],tables=tables),indent=2))
