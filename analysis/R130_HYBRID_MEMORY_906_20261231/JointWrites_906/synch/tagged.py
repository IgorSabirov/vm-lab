"""Recompute witnesses with named carriers and ordinary Python tuples."""
from csv import DictReader
from collections import Counter
import sys
Z=('',0)
def start(word):
    counts=Counter()
    def tag(bit):
        counts[bit]+=1
        return bit+str(counts[bit]),3
    return tuple((tag('A') if x=='5' else Z,tag('B') if x=='A' else Z) for x in word)
def show(z):
    return ''.join('0123456789ABCDEF'[(0,1,4,5)[a[1]]+2*(0,1,4,5)[b[1]]] for a,b in z)
def Q(z,d):
    return tuple((z[(i+d)%len(z)][0],b) for i,(a,b) in enumerate(z))
def L(z,d,patch=None):
    out=[]
    for j,(a,b) in enumerate(z):
        row=[]
        for i,(tag,c) in enumerate((a,b)):
            free=(0,2,1,3)[c]
            y=(c+d-1)%3+1 if a[1] and b[1] else free
            if (j,i)==patch:
                assert a[1] and b[1] and (y==3)!=(c==3)
                y=free
            row.append((tag,y))
        out.append(tuple(row))
    return tuple(out)
def I(z,d):
    def join(u,v):
        key=(u[0][1],u[1][1],v[0][1],v[1][1])
        return (u[0],v[1]) if key==(1,0,0,1) else (v[0],u[1]) if key==(0,2,2,0) else None
    if join(z[-1],z[0]):
        z=z[-1:]+z[:-1]
    out=[]; actions=set();i=0
    e=sum(bool(a[1] and b[1]) for a,b in z)
    while i<len(z):
        a,b=z[i];c=join(z[i],z[(i+1)%len(z)])
        if c:
            a,b=c
            actions.add(('J'+str(a[1]),a[0],b[0]))
            e+=a[1]==(2 if d>0 else 1);i+=1
            out.append(c)
        elif a[1]==b[1] and a[1] in (1,2):
            actions.add(('S'+str(a[1]),a[0],b[0]))
            e-=a[1]==(2 if d>0 else 1)
            out.extend(((a,Z),(Z,b)) if a[1]==1 else ((Z,b),(a,Z)))
        else:
            out.append((a,b))
        i+=1
    return tuple(out),sorted(actions),e
def step_after_L(z,d):
    src=Q(z,d) if d<0 else z
    out,i,e=I(src,d)
    return (out if d<0 else Q(out,d)),i,e,show(src)
def patch(cell):
    return int(cell[:-1]),'AB'.index(cell[-1])
def check(r,verbose=False):
    d,k,l=map(int,(r['dir'],r['k'],r['l']))
    z=start(r['start'])
    if d>0:
        z=Q(I(z,d)[0],d)
    if verbose:
        print('start',r['start'],'dir',d)
    for h in range(k):
        z=step_after_L(L(z,d),d)[0]
    x=y=z
    patches=dict(zip([k,l],map(patch,r['tweaks'].split())))
    touched=[]
    for h in range(k,l+1):
        p=patches.get(h)
        if p:
            j,s=p
            bx=L(x,d);by=L(y,d)
            if int(r['baseAlso']): L(x,d,p)
            touched.append(y[j][s][0])
            if verbose: print('write',h,p,'in',y[j],'natural',by[j],'patch',L(y,d,p)[j])
        x=L(x,d);y=L(y,d,p)
        if h<l:
            x,a,m,_=step_after_L(x,d)
            y,b,n,_=step_after_L(y,d)
            assert a==b and m==n
    assert (show(x),show(y))==(r['postL'],r['alt'])
    origin=x,y;first=None;clock='';diffs=[]
    assert int(r['first_E'])==-1
    R=int(r['return_step'])
    for h in range(R):
        x,a,m,s=step_after_L(x,d)
        y,b,n,t=step_after_L(y,d)
        assert m==n
        clock+=str(m)
        if a!=b:
            diffs.append(l+h+(d>0))
            if first is None:
                first=h+(d>0)
                if verbose: print('first use',l+first,'before I',s,t,'I',a,b,'E',m,'out lengths',len(x),len(y))
        x=L(x,d);y=L(y,d)
    assert first==int(r['first_I'])
    p=int(r['rotation'])
    assert show(y[p:]+y[:p])==show(origin[1])
    assert show(origin[0]) in show(x)*2 and len(x)==len(origin[0])
    if verbose: print('E',clock,'diff steps',diffs,'R',R,'post return',show(x),show(y),'tagged alt return',y[p:]+y[:p]==origin[1])
    return tuple(touched),tuple(diffs)
if __name__=='__main__':
    count=Counter();examples=set()
    for r in DictReader(open('witness_pair.csv')):
        key=r['dir'],int(r['l'])-int(r['k'])
        tags,diffs=check(r,key not in examples)
        examples.add(key)
        count[key+(len(set(tags)),len(diffs))]+=1
        if 'demo' in sys.argv: break
    print(count)
