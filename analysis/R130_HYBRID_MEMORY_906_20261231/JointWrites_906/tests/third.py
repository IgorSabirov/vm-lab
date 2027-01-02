"""Look for path with cost three landing on another natural G3 orbit."""
from lineage import *
from collections import Counter
import itertools
def rows(f):
    with open(f) as stream:yield from csv.DictReader(stream)
def after(x,changes=()):
    u=I(x)[0]
    v=L(u,-1)
    for tag in changes:
        c,p=locate(u,tag)
        assert p and (c==3)!=(locate(v,tag)[0]==3)
        v=recolour(v,tag,FREE[c])
    return Q(v,-1)
def E(x):
    ops=I(x)[1]
    return sum(bool(a[1] and b[1]) for a,b in x)+sum((o=='J1')-(o=='S1') for o,_,_ in ops)
def rotate_to(x,w):
    idx=(word(x)*2).find(w)
    assert idx!=-1 and len(x)==len(w)
    return x[idx:]+x[:idx]
phase={};labels={}
for r in rows('allcol/actual_graph.csv'):
    if int(r['dir'])!=-1:continue
    a=r['orbit'];x=Q(L(start(a),-1),-1)
    for i in range(int(r['P'])):
        labels[a,i]=x
        phase[canonical(word(x))]=(a,i)
        x=after(x)
def changes(orbit,path):
    seq=[(int(u),w) for u,w in (q.split(':') for q in path.split())]
    p,w=seq[0];z=rotate_to(labels[orbit,p],w)
    patches=[];u0=z
    for j,(q,target) in enumerate(seq[1:]):
        v=I(z)[0]
        nat=Q(L(v,-1),-1)
        if q==0:
            ref=after(labels[orbit,p]);shift=(word(ref)*2).find(word(labels[orbit,0]));assert shift>=0
            nat=nat[shift:]+nat[:shift]
        delta=[]
        for i,(a,b) in enumerate(nat):
            m=int(target[i],16)
            for bit,(name,col) in enumerate((a,b)):
                tgt=(m>>bit)&5
                if tgt!=(0,1,4,5)[col]:
                    c,pair=locate(v,name)
                    assert pair and tgt==(0,1,4,5)[FREE[c]] and (col==3)!=(c==3)
                    delta.append((j,name,pair))
                    nat=recolour(nat,name,FREE[c])
        assert word(nat)==target
        patches.extend(delta);z=nat;p=q
    return u0,seq[0][0],patches,len(seq)-1
def test(u,patches,sign):
    z=u
    for h in range(max(j for j,_,_ in patches)+1):
        try:z=after(z,[tag for k,(j,tag,p) in enumerate(patches) if h==j and sign>>k&1])
        except AssertionError:return None
        u=after(u)
        if h<max(j for j,_,_ in patches) and I(u)[1]!=I(z)[1]:return None
    h+=1
    t=None
    for i in range(72):
        if I(u)[1]!=I(z)[1] and t is None:t=h+i
        if E(u)!=E(z):return t,h+i
        z=after(z);u=after(u)
    return t,None
counts=Counter();examples=[];clusters=Counter()
for r in rows('allcol/actual_paths.csv'):
    if int(r['minimum'])<0:continue
    alt=canonical(r['other'])
    if alt not in phase:continue
    a=r['orbit'];b,l=phase[alt]
    counts[int(r['minimum']),a!=b]+=1
    if r['minimum']!='3' or a==b:continue
    u,startk,edits,length=changes(a,r['path_preI'])
    assert len(edits)==3
    nd=len(set(j for j,k,h in edits)); nt=len(set(k for j,k,h in edits))
    gap=length-max(j for j,_,_ in edits)-1
    
    tabs=[test(u,edits,sl) for sl in range(1,8)]
    nvalid=sum(t is not None for t in tabs[:-1])
    changing=sum(t is not None and t[1] is not None for t in tabs[:-1])
    clusters[nd,nt,gap>0,nvalid,changing]+=1
    assert tabs[-1]==(length,None)
    examples.append((length,startk,a,b,l,edits,tabs,r))
print(counts)
print('Triples profiled',len(examples),clusters)
if examples:
    length,startk,a,b,l,edits,tabs,r=min(examples,key=lambda x:(-sum(t is not None and t[1] is not None for t in x[6][:-1]), -(x[0]-max(t[0] for t in x[5])>1),-len(set(t[0] for t in x[5])),x[:5]))
    print(a,b,'path begins at I',startk,'alternate joins I',l)
    print(edits,tabs,r)
    base=labels[a,startk]
    z=base
    print('start at pre-I',word(z))
    for j in range(length):
        v=I(z)[0]
        patch=[tag for i,tag,p in edits if i==j]
        assert I(base)[1]==I(z)[1] and E(z)==E(base)
        for t in patch:print('intervention k',startk+j+1,t,locate(v,t),locate(L(v,-1),t),FREE[locate(v,t)[0]])
        z=after(z,patch);base=after(base)
    assert canonical(word(z))==canonical(word(labels[b,l]))
    print('first difference k',startk+length,word(base),word(z),names(I(base)[1]),names(I(z)[1]),'E',E(base),E(z))
    print('same as natural',b,'k',l,word(labels[b,l]))
    for h in range(72):
        assert E(base)==E(z)
        z=after(z);base=after(base)
