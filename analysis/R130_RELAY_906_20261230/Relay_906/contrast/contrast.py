"""Three physical preparations on the rotating branch through 7BC.
All comparisons of clocks and roles take place AFTER the physical steps.
"""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
for src in (here.parent/'src',here.parent/'Roles_906'/'src',here/'src'):
    if (src/'confirm.py').exists():
        sys.path.insert(0,str(src));break
from confirm import *
if not __debug__: raise ValueError('assertions required')

D=(-2,0,2)
def W(k,d):
    assert d in D and k>=0
    return '400A'+'0'*(3+2*k+d)+'102'+'0'*(3+2*k-d)+'5008'+'0'*(4+2*k)
def H(k):return 3*k*k+22*k
def dump(name,names,rows):
    with (here/(name+'.csv')).open('w',newline='')as f:
        wr=csv.writer(f,lineterminator='\n');wr.writerow(names.split());wr.writerows(rows)
def dense_trace(w,s,n,trace=None):
    z=dense.parse(w);rec=[]
    for t in range(n):
        f,v=dense.step(z,s)
        assert canon(dense.step(v,-s)[1])==canon(z)
        ct=Counter(m for m,a,b in f)
        y=int(any(i==2 and m&6==6 for m,i,j in f))
        p=marks(f,s)
        row=(s*(len(v)-len(z)),y,ct[7],ct[11],ct[7]+ct[11],len(p),ct[3],ct[12])
        rec.append(row)
        if trace!=None:
            trace.append([w,s,t,*row,' '.join(str(i)+str(j)for i,j,a,b in p),cut(f)])
        z=v
    return rec,canon(z)
def reverse_proof(d,aff):
    r=induct.find(W(0,d),-1)
    assert r['anchor']==0 and r['duration0']==25 and r['duration_slope']==r['delta_L']==6
    # pre-I. Q^-1 gives A a physical displacement +1, L^-1 swaps
    # all singletons. Reflected origin B0 at physical position 3.
    assert r['state']==(21,(2,16-d,10,0,15-d,8),(1,2,3,3,2,1))
    assert r['delta_x']==[0,4,2,0,4,2] and r['kappa']=='6'
    E,I=body(r)
    expected=[(2,0,0,0,1,3),(2,0,1,1,2,2),(2,0,2,2,3,1),
              (9+d,2,0,1,3,1),(9-d,2,1,2,1,3),(11,2,2,0,2,2),
              (18,4,0,2,2,2),(18-d,4,1,0,3,1),(18+d,4,2,1,1,3)]
    assert E==sorted(expected)
    assert I==[(1,0,1,1,'3'),(2,0,1,1,'C'),(10,2,2,0,'3'),(11,2,2,0,'C'),(17,4,0,2,'3'),(18,4,0,2,'C')]
    assert [(t,h)for t,h,i,j,a,b in E if i==2 and a>=2 and b%2]==[(2,0)]
    for t,h,i,j,m in I:
        aff.append([d,'I',t,h,str(i)+str(j),m])
    for t,h,i,j,a,b in E:
        aff.append([d,'E',t,h,str(i)+str(j),str(a)+str(b)])
    # For each C, the next crossing of its A is 13, that of its B is 31.
    # Time coordinates of the next block relative to this block.
    stages=E+[(t+h+25,h+6,i,j,a,b)for t,h,i,j,a,b in E]
    for t,h,i,j,m in I:
        if m!='C': continue
        for u,p,col in ((2,i,(1,3)),(3,j,(3,1))):
            q=next(a for a in stages if a[0]>t and a[u]==p)
            assert q[1]>=h and q[4:]==col
    return r,E,I

def forward_proof(d,blocks,later):
    w=W(0,d);r=induct.find(w,1);E,I=body(r)
    assert r['kappa']=='9/4' and r['delta_L']==36 and r['duration_slope']==576
    # Middle block isolates the seam on both sides.
    ee=sum([at(r,E,k)for k in range(3)],[])
    ii=sum([at(r,I,k)for k in range(3)],[])
    # Validate affine time order including simultaneous separate events
    # and gaps from each I to the next, also across a block boundary.
    T,V=r['duration0'],r['duration_slope']
    ev=sorted([(t,h,'I',i,j)for t,h,i,j,m in I]+[(t,h,'E',i,j)for t,h,i,j,a,b in E])
    assert all(g>=h and (g==h if y==x else True)for (x,h,*_),(y,g,*_) in zip(ev,ev[1:]+[(ev[0][0]+T+ev[0][1],ev[0][1]+V)]))
    both=Counter()
    for t,i,j,m in at(r,I,1):
        if m!='84' or (t+1,i,j,'12') not in ii:continue
        assert (t,i,j,2,2) in ee
        # In k>=1 successive positive gaps cannot contract to 1.
        # Verify that the two events have an identical affine slope.
        assert any((u+1,h,i,j,'12') in I and u+h+T==t for u,h,a,b,mask in I if mask=='84' and (a,b)==(i,j))
        for a,p in [(1,i),(2,j)]:
            f=next(v for v in ee if v[0]>t and v[a]==p)
            both[a,10*f[3]+f[4]]+=1
            later.append([d,t,str(i)+str(j),'AB'[a-1],f[0],str(f[1])+str(f[2]),10*f[3]+f[4]])
    assert both==Counter({(a,x):3 for a,cs in [(1,[33,21,32,23]),(2,[33,12,23,32])] for x in cs})
    assert sum(1 for u,h,i,j,m in I if m=='84'and (u+1,h,i,j,'12')in I)==12
    blocks.append([w,d,1,r['anchor'],T,V,36,r['kappa']])

def when(traces,idx):
    sigs=[[]for _ in traces]
    first=last=-1
    for t,rows in enumerate(zip(*traces)):
        for a,b in zip(sigs,rows):a.append(tuple(b[i]for i in idx))
        n=len(set(map(tuple,sigs)))
        if n>1 and first<0:first=t
        if n==3:last=t;break
    return first,last

def main():
    aff=[];blocks=[];trace=[];horizon=[];later=[];triples=[]
    assert rot(W(0,0))==rot(cut(dense_trace('7BC',-1,38)[1]))
    for d in D:
        r,E,I=reverse_proof(d,aff)
        blocks.append([W(0,d),d,-1,0,25,6,6,r['kappa']])
        forward_proof(d,blocks,later)
    for k in (0,1,2,5,10):
        n=21+6*k
        assert len(set(rot(W(k,d))for d in D))==3
        assert rot(W(k,0))==rot(cut(dense_trace('7BC',-1,38+H(k))[1]))
        for d in D:
            w=W(k,d);assert len(w)==n
            a1=tuple(int(v,16)for v in w)
            mirror=tuple((m&5)*2+((m&10)//2)for m in (a1[(16+4*k-i)%n]for i in range(n)))
            assert ''.join('%X'%m for m in mirror)==W(k,-d)
            assert dense_trace(w,-1,25+6*k)[1]==canon(dense.parse(W(k+1,d)))
            assert dense_trace(w,1,H(k))[1]==canon(dense.parse(W(0,d)))
            e,i,*_=dense_data(w,1,18+4*k)
            assert i[:2]==[(4+2*k,0,2,'84'),(5+2*k,0,2,'12')]
            assert next(v for v in e if v[1]==1)==(4+2*k+d,1,0,3,1)
            assert next(v for v in e if v[2]==1)==(4+2*k-d,2,1,1,3)
            assert next(v for v in e if v[1]==0 and v[0]>4+2*k)==(11+4*k-d,0,1,3,1)
            assert next(v for v in e if v[2]==2 and v[0]>4+2*k)==(11+4*k+d,1,2,1,3)
            triples.append([k,d,w,2,9+2*k+d,9+2*k-d,4+2*k+d,4+2*k-d,4+2*k,11+4*k-d,11+4*k+d])
        for s in [-1,1]:
            n0=H(k)+100 if s>0 else 90+24*k
            paths=[dense_trace(W(k,d),s,n0,trace if not k else None)[0]for d in D]
            dy=when(paths,[0,1])
            assert dy==((-1,-1)if s<0 else (H(k)+30,H(k)+41))
            assert when(paths,[2])==((7+2*k,9+2*k)if s<0 else (2+2*k,4+2*k))
            assert when(paths,[3])==when(paths,[2])
            assert when(paths,[5])[1]==-1
            assert when(paths,[4])[1]==-1
            assert all(a[0]==b[0] and a[2:4]==b[3:1:-1] and a[4:]==b[4:]for a,b in zip(paths[0],paths[-1]))
            horizon.append([k,s,n0,H(k),*dy,*when(paths,[2]),*when(paths,[4]),*when(paths,[5])])
    dump('preparations','k d word C_minus E01_minus E12_minus E10_plus E21_plus merge_plus E01_plus E12_plus',triples)
    dump('horizon','k sign tested H DY_first DY_all mask7_first mask7_all pooled_first pooled_all Ecount_first Ecount_all',horizon)
    dump('trace','word sign t D Y2 M7 MB pooled Ecount M3 MC E preI',trace)
    dump('affine','d type offset slope pair colors_or_operation',aff)
    dump('blocks','word d sign anchor duration slope growth kappa',blocks)
    dump('forward','d merge84 pair line next_t next_pair next_colours',later)
    print('contrast',len(blocks),'signed blocks,',len(triples),'preparations,',len(later),'forward endpoints')
if __name__=='__main__':main()
