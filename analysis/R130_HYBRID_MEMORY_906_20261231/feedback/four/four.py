"""Audit previously chosen correction plans. No output feeds the controller."""
import csv,sys,json
from functools import lru_cache
from collections import Counter
from pathlib import Path
src=Path(sys.argv[1])
sys.path.insert(0,str(src/'synch'))
from tagged import Q,I,L,show,Z
def rows(f):
    with open(f) as stream:yield from csv.DictReader(stream)
def decode(w):return bytes(int(x,16) for x in w)
def canon(w):return min(w[k:]+w[:k] for k in range(len(w)))
def shifted(w,s):return bytes((a&10)|(b&5) for a,b in zip(w,w[s:]+w[:s]))
F=(0,4,0,0,1,5)
G={-1:(0,5,0,0,1,4),1:(0,4,0,0,5,1)}
def recolour(c,s):
    f=G[s] if c&5 and c&10 else F
    return f[c&5]+2*f[(c&10)//2]
lut={s:bytes(recolour(m,s) for m in range(16))+bytes(240) for s in (-1,1)}
@lru_cache(maxsize=250000)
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
    return v,v.translate(lut[s]),e
def labelled(w):
    def f(j,k,m):
        c=(m>>k)&5
        return (('AB'[k]+str(j)),(0,1,0,0,2,3)[c]) if c else Z
    return tuple((f(j,0,m),f(j,1,m)) for j,m in enumerate(w))
def normal(z):
    w=show(z);p=(w*2).index(canon(w));return z[p:]+z[:p]
def check(z,i,s):
    a,b=z[i]
    return a[1] and b[1] and (a[1]==3)!=((a[1]+s-1)%3+1==3)
def classes(s,base,y):
    # First unequal E measured after the second L.
    for h in range(72):
        _,base,a=arc(base,s);_,y,b=arc(y,s)
        if a!=b:return h,a,b
    return None
def certify(w,v,s):
    x,y=w,v
    for h in range(72):
        _,x,e=arc(x,s);_,y,g=arc(y,s)
        assert e==g
    assert canon(x)==canon(w) and canon(y)==canon(v)
def key(x):return '/'.join(map(str,x)) if x else 'none_72'
@lru_cache(None)
def run(s,w,command,last):
    t,u,f,g,v,b=command.split(':')
    assert f==b=='A'
    t,u,g,v=map(int,(t,u,g,v))
    for j in range(t):pre,w,_=arc(w,s)
    z=labelled(canon(pre))
    assert check(z,u,s)
    xy=[L(z,s),L(z,s,(u,0))]
    same=True
    for j in range(g):
        orders=[];clocks=[]
        for k,r in enumerate(xy):
            z,ops,e=I(Q(r,-1) if s<0 else r,s)
            orders.append(ops);clocks.append(e)
            xy[k]=L(Q(z,1) if s>0 else z,s) if j+1<g else normal(Q(z,1) if s>0 else z)
        assert clocks[0]==clocks[1]
        same &= orders[0]==orders[1]
    z0,z1=xy
    assert check(z1,v,s)
    x00=decode(show(L(z0,s)));x10=decode(show(L(z1,s)))
    x11=decode(show(L(z1,s,(v,0))))
    assert x11==decode(last)
    certify(x00,x11,s)
    ten=classes(s,x00,x10)
    a,partner=z1[v][0][0],z1[v][1][0]
    i=next(i for i,c in enumerate(z0) if c[0][0]==a)
    sameB=z0[i][1][0]==partner
    possible=bool(check(z0,i,s))
    tag='same_pair' if sameB and possible else 'different_partner' if possible else 'solo' if not z0[i][1][1] else 'no_write'
    one=classes(s,x00,decode(show(L(z0,s,(i,0))))) if possible else None
    status='unavailable'
    if possible:
        if one and ten:
            if one==ten:status='same'
            elif one[0]==ten[0]:status='different_E'
            else:status='different_time'
        else:status='at_least_one_unresolved'
    assert sameB and possible and one==ten and ten and ten[1]-ten[2]==1
    assert show(z1)[v]==show(z0)[i]
    return dict(same_canonical_index=int(i==v),same_cell=int(show(z1)[v]==show(z0)[i]),same_I_until_second=int(same),second=tag,single10=key(ten),single01=key(one) if possible else 'not_defined',status=status,
       strict_xnor=int(bool(sameB and possible and one==ten and ten and ten[1:]==(2,1))),
       same_port_xnor=int(bool(possible and one==ten and ten and ten[1:]==(2,1))),
       second_mask=show(z1)[v],without_first_mask=show(z0)[i],b_second=partner,b_without_first=z0[i][1][0])
records=[]
for r in rows(sys.argv[2]):
    assert r['restore']==r['clock']=='1'
    records.append(dict(id=r['id'],s=r['s'],**run(int(r['s']),decode(r['post0']),r['position_plan'],r['post2'])))
assert len(records)==19944
with open(sys.argv[3],'w') as stream:
    writer=csv.DictWriter(stream,fieldnames=records[0].keys());writer.writeheader();writer.writerows(records)
out={}
for sign in ['-1','1']:
    group=[r for r in records if r['s']==sign]
    assert len(group)==9972
    data={name:dict(Counter(r[name] for r in group)) for name in ['same_canonical_index','same_cell','same_I_until_second','second','status','strict_xnor','same_port_xnor']}
    for item in ['single10','single01']:
        data[item+'_base_perturbed']=dict(Counter(r[item].split('/',1)[-1] for r in group))
        data[item+'_latencies']=dict(Counter(r[item].split('/',1)[0] for r in group))
    out[sign]=data
print(json.dumps(out,indent=2))
