"""Cross-orbit decoding of signed field differences with a local colour address."""
import csv,sys,json
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path
src=Path(sys.argv[1])/'synch'
def rows(f):
    with open(f) as stream: return list(csv.DictReader(stream))
orbits=[r['orbit'] for r in rows(src/'classify.csv')]
witnesses=rows(src/'witness_pair.csv')
def decode(w):return bytes(int(x,16) for x in w)
def canon(w):return min(w[k:]+w[:k] for k in range(len(w)))
def shifted(w,s):
    return bytes((a&10)|(b&5) for a,b in zip(w,w[s:]+w[:s]))
F=(0,4,0,0,1,5)
G={-1:(0,5,0,0,1,4),1:(0,4,0,0,5,1)}
def recolour(c,s):
    f=G[s] if c&5 and c&10 else F
    return f[c&5]+2*f[(c&10)//2]
lut={s:bytes(recolour(m,s) for m in range(16))+bytes(240) for s in (-1,1)}
@lru_cache(maxsize=180000)
def arc(w,s):
    if s<0:w=shifted(w,-1)
    if (w[-1],w[0]) in ((1,2),(8,4)): w=w[-1:]+w[:-1]
    y=bytearray();i=0;e=0
    while i<len(w):
        a,b=w[i],w[(i+1)%len(w)]
        if (a,b)==(1,2):y.append(3);i+=1;e+=s<0
        elif (a,b)==(8,4):y.append(12);i+=1;e+=s>0
        elif a==3:y.extend((1,2));e+=s>0
        elif a==12:y.extend((8,4));e+=s<0
        else:y.append(a);e+=bool(a&5 and a&10)
        i+=1
    v=shifted(bytes(y),1) if s>0 else bytes(y)
    return v,v.translate(lut[s]),e,s*(len(y)-len(w))
def inject(pre,w,cmd):
    c=int(cmd[1],16)
    if pre.count(c)!=1:return None
    i=pre.index(c)
    bit={'A':1,'B':2}[cmd[0]];p=5*bit
    assert (c&5) and (c&10) and ((c&p)==p)!=((w[i]&p)==p)
    return w[:i]+bytes([(w[i]&~p)|bit*F[(c&p)//bit]])+w[i+1:]
@lru_cache(maxsize=13000)
def guard(y,s,script):
    """No target state here. Run a dry plan to avoid singletons."""
    t,a,g,b=script.split(':');t=int(t);g=int(g)
    for h in range(1,t+g+1):
        pre,y,e,d=arc(y,s)
        if h in (t,t+g):
            y=inject(pre,y,a if h==t else b)
            if y is None:return False
    return True
def probe(x,y,s,script):
    t,a,g,b=script.split(':');t=int(t);g=int(g)
    clock=True;restore=True
    for h in range(1,t+g+73):
        if h>t+g:restore &= len(x)==len(y) and x in y*2
        _,x,f,_=arc(x,s)
        pre,y,e,_=arc(y,s);clock &= e==f
        if h in (t,t+g):
            y=inject(pre,y,a if h==t else b)
            assert y is not None
        if h==t+g:mark=y
    assert len(y)==len(mark) and y in mark*2
    return 'ok' if clock and restore else ('wrong_target' if clock else 'clock_changed')
def phases(r,s):
    i=int(r['id'])-1
    x,y=[decode(witnesses[i][k]) for k in ['postL','alt']]
    if s>0:x,y=x.translate(lut[1]),y.translate(lut[1])
    for h in range(int(r['trigger'])+1):
        _,x,e,d=arc(x,s);_,y,f,b=arc(y,s);assert e==f
        assert (h==int(r['trigger']))==(d!=b)
    assert canon(y)==decode(r['post0'])
    live=[];ref=[]
    for _ in range(72):
        _,x,e,d=arc(x,s);_,y,f,b=arc(y,s)
        assert e==f
        live.append(str(b+4));ref.append(str(d+4))
    assert ''.join(live)==r['d_live'] and ''.join(ref)==r['d_template']
    return x,y
def key(r):
    return tuple(int(a)-int(b) for a,b in zip(r['d_live'],r['d_template']))
def evaluate(records,s,mode):
    select=key if mode=='signed' else lambda r:tuple(map(abs,key(r)))
    db=defaultdict(lambda:defaultdict(set))
    for r in records:
        if int(r['de'])==1:db[select(r)][r['local_plan']].add(orbits[int(r['id'])-1])
    out=Counter();seen=set()
    for r in records:
        obs=select(r);orb=orbits[int(r['id'])-1]
        menu=[cmd for cmd,groups in db[obs].items() if groups-{orb}]
        if not menu:out['missing']+=1;continue
        if len(menu)>1:out['conflicting']+=1;continue
        script=menu[0]
        if not guard(decode(r['post0']),s,script):out['address_tie']+=1;continue
        x,y=phases(r,s);result=probe(x,y,s,script)
        out[result]+=1
        if result=='ok':seen.add(orb)
    assert sum(out.values())==len(records)
    return dict(records=len(records),keys=len(db),restored_orbits=len(seen),cases=dict(out))
def summary(a):
    dist=lambda name:dict(sorted(Counter(int(r[name]) for r in a).items()))
    def rng(key):return [min(float(r[key]) for r in a),max(float(r[key]) for r in a)]
    return dict(total=len(a), field_end=rng('field_end'), latencies=rng('delay'), gaps=dist('gap'),
       **{k:dist(k) for k in ['d','de','E','Esector','strict','hit_oracle','pairs','restore','clock','unique_cells','asymmetric']})
raw=rows(sys.argv[2])
assert len(raw)==19944
out={}
for sign in [-1,1]:
    a=[r for r in raw if int(r['s'])==sign]
    assert len(a)==9972
    out[sign]={'main':summary(a)}
    for mode in ('signed','absolute'):out[sign][mode]=evaluate(a,sign,mode)
print(json.dumps(out,indent=2))
