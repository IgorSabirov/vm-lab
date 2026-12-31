"""Closed-corpus demonstration from mask stream through an actual controlled orbit."""
from common import *
import re,cmath,math
programs={int(z['row']):z for z in read(out/'return.csv')}
raw={i:r for i,r in enumerate(read(R/'JointWrites_906/allcol/actual_paths.csv'),1) if i in programs}
assert len(raw)==len(programs)==29126
# Compile first successful certificate at each (cyclic altered word, inferred reference).
available={}
for i,x,y,b,path in items:
    z=programs[i]
    if int(z['edits'])<0:continue
    s=raw[i]['other'];r=(encode(y)*2).find(s)
    assert r>=0
    available.setdefault((y,x),(r,z['plan']))
# A separate observer. Recover its 20 inputs from lengths of actual observations.
index={(O(w),d[w][:20]):w for w in clean}
assert len(index)==31428
@memo(None)
def hist(w):
    a=[];v=w
    for j in range(72):
        a.append(O(v));v=nxt[v]
    assert v==w
    return a[-20:]
@memo(None)
def mask(s):return O(decode(s))
def detect(seq):
    it=iter(seq);m=next(it);h=b''
    for j,p in enumerate(it):
        if len(h)==20:
            x=index[m,h]
            if O(nxt[x])!=p:return j,x
        h=(bytes([len(m)-len(p)+8])+h)[:20];m=p
    raise AssertionError
# Inverse free step on the same section. G3 tags are not used in detection.
fwd=bytes([0,4,8,12,1,5,13,9,2,14,10,6,15,11,7,3])+bytes(240)
assert all(fwd[L[t]]==t for t in range(16))
def invQ(w):return bytes((c&10)|(q&5) for c,q in zip(w,w[1:]+w[:1]))
def previous(post):
    w=invQ(post).translate(fwd)
    # I is its own inverse, undo the trailing Q^-1 L^-1 of the simulator.
    return norm(invQ(step(w)[0]).translate(fwd))
def apply_post(w,actions):
    u=bytearray(invQ(w))
    # inverse of the native L^-1 gives the input of this layer
    src=u.translate(fwd)
    for k,p in actions:
        bit=int(p=='B');v=src[k];a=(v>>bit)&5
        assert v&5 and v&10 and ((a==5)!=(((u[k]>>bit)&5)==5))
        free={1:4,4:1,5:5}[a]
        u[k]=(u[k]&~(5<<bit))|(free<<bit)
    return Q(bytes(u))
@memo(None)
def next_frame(w):
    v,e,op=step(w)
    if (w[-1],w[0]) in ((1,2),(8,4)):v=v[1:]+v[:1]
    return v,e,op
@memo(None)
def execute(y,x):
    if (y,x) not in available:return None
    rotation,record=available[y,x]
    a=x;u=v=turn(y,rotation)
    edits={}
    for m in record.strip('/').split('/'):
        when,s=m.split('@');edits[int(when)]=[(int(k),p) for k,p in re.findall(r'(\d+)([AB])',s)]
    assert min(edits)>=1 and max(edits)<72
    # a is the unmodified target; u is the freely disturbed branch; v is actively corrected.
    diff=[];ec=[];field=0j;r=cmath.exp(1j)
    for t in range(72):
        b,e,op=next_frame(a);q,h,cmd0=next_frame(u);p,k,cmd1=next_frame(v)
        assert e==h==k and cmd0==cmd1 and len(p)==len(q) and len(u)==len(v)
        delta=(len(v)-len(p))-(len(a)-len(b))
        field=r*field+(r-1)*delta/2
        diff.append(delta);ec.append(e)
        if t in edits:p=apply_post(p,edits[t])
        a,u,v=b,q,p
    assert same(a,x) and same(v,x) and same(u,y)
    assert any(diff)
    return rotation,record,sum(map(len,edits.values())),min(edits),max(edits),abs(field),signed(bytes(8+k for k in diff))
rows=[];no=0;ok=0;bad=0;control=0
for i,x,y,b,path in items:
    tokens=[t.split(':')[1] for t in path];last=decode(tokens[-1]);post=step(last)[0]
    start=word(tokens[0]);frames=hist(start)+[mask(t) for t in tokens]+[O(post)]
    t,forecast=detect(iter(frames))
    assert t==len(frames)-2 and forecast==x
    live=previous(post);assert live==y
    z=execute(live,forecast)
    if z is None:no+=1
    else:
        assert z[2]<=b
        ok+=1
    rows.append([i,b,encode(y),encode(x),int(z is not None),*(z if z else ['']*7)])
    if len(rows)%5000==0:print(len(rows),ok,no,flush=True)
write('execution.csv','row minimum Y X success rotate_left program edits first last delta_abs delta_d',rows)
print('totals',len(rows),ok,no,len(available),'max',max(z[10] for z in rows if z[4]))
