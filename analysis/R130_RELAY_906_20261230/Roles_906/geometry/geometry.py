"""Reverse G. Tail geometry in a role frame. Nothing is fed back into dense.step."""
import sys,csv
from collections import Counter,defaultdict
from pathlib import Path
here=Path(__file__).resolve().parent
source=here.parent
sys.path.insert(0,str(source/'src'))
import dense
if not __debug__: raise RuntimeError('Run without -O')
dense.law='G'

def cyclic(z,p):
    return z[p:]+z[:p]

def cuts(z):
    for l,(m,a,b) in enumerate(z):
        t,c,d=z[(l+1)%len(z)]
        if m in (3,12): yield a,b,'%X'%m
        if (m,t)==(1,2): yield a,d,'12'
        if (m,t)==(8,4): yield c,b,'84'

def identify(states):
    pairs=defaultdict(str)
    for z in states:
        for a,b,mask in cuts(z): pairs[a,b]+=mask
    assert sorted(pairs.values())==['12','3C','C']
    roles={mask:pair for pair,mask in pairs.items()}
    return [roles[t] for t in ['12','C','3C']]  # M,U,V

def frame(z,roles):
    A,B=zip(*roles)
    out=[(m,A.index(a) if a!=None else None,B.index(b) if b!=None else None) for m,a,b in z]
    return cyclic(out,next(i for i,v in enumerate(out) if v[1]==0))

def coords(z,n):
    p={v[n]:k for k,v in enumerate(z) if v[n]!=None}
    return [p[t] for t in range(3)]  # M,U,V

def colour(m,n):
    return ((m>>(n-1))&1)+2*((m>>(n+1))&1)

def shape(z):
    n=len(z)
    a,u,v=coords(z,1)
    b,w,h=coords(z,2)
    return ((v-a)%n,(u-v)%n,(a-u)%n), ((w-b)%n,(h-w)%n,(b-h)%n)

def signature(z):
    A,B=shape(z)
    return A[2]==B[0]==1 and A[1]>=2 and B[1]>=2

def pattern(x,y,k):
    masks='4'+'0'*(x-1)+'102'+'0'*(y-1)+'88'+'0'*(2*k)+'4'
    return frame(dense.parse(masks),[(0,1),(2,2),(1,0)])

def crossings(z):
    for a,b,m in cuts(z):
        if m=='12':yield a,b,1,1
    for m,a,b in z:
        if a!=None and b!=None and m!=3: yield a,b,colour(m,1),colour(m,2)

def verify(x,y,k):
    S=x+y+2; z=pattern(x,y,k)
    actions=[]; E=[]; flat=Counter(); native=Counter()
    for q in range(S+3):
        f,z1=dense.step(z,-1)
        if k==5: assert f[-1][0]==z1[-1][0]==0   # insertion seam
        v=int(3<=q<=S); r=int(q>=2)  # second growth of the long gaps occurs at S+2
        a,b=shape(f)
        assert shape(z)==(a,b)
        assert a==(x+v,y+4+2*k+r,1) and b==(1,x+4+2*k+r,y+v)
        for n,sign in ((1,1),(2,-1)):
            M,U,V=coords(f,n)
            occ=lambda p:f[p%len(f)][n]!=None
            assert all((occ(p-sign) and not occ(p-2*sign))==(p==M) and
                       (not occ(p-sign) and occ(p+sign))==(p==U) for p in (M,U,V))
            c=tuple(colour(f[p][0],n) for p in (M,U,V))
            if len(set(c))==1:
                flat[n]+=1
                if not list(cuts(f)): native[n]+=1
        actions.extend((q,*t) for t in cuts(f))
        for a,b,c,d in crossings(f):
            assert (c-1+b+(a==1))%3==0 and (d-1+a+(b==1))%3==0
            E.append((q,a,b,c,d))
        z=z1
    assert actions==[(1,2,2,'3'),(2,2,2,'C'),(S,0,0,'12'),(S+2,1,1,'C')]
    assert sorted(E)==sorted([(2,2,2,2,2),(x+2,0,2,2,1),(x+3,1,2,1,3),
        (y+2,2,0,1,2),(y+3,2,1,3,1),(S,0,0,1,1),
        (S+1,0,1,3,3),(S+1,1,0,3,3),(S+2,1,1,2,2)])
    n=len(z); assert n==S+5+2*k
    z=cyclic(z,coords(z,1)[0])
    assert coords(z,1)==[0,n-1,x] and coords(z,2)==[n-3,n-2,x+4+2*k]
    assert all([colour(z[p][0],i) for p in coords(z,i)]==[2,2,1] for i in (1,2))
    for _ in range(2+2*k):
        f,z=dense.step(z,-1)
        assert signature(f) and not list(cuts(f)) and not list(crossings(f))
    assert cyclic(z,coords(z,1)[0])==pattern(x,y,k+1)
    return flat[1],flat[2],native[1],native[2]

def main():
    out=[];hist=Counter()
    for row in csv.DictReader((source/'inputs/rays.csv').open()):
        if row['kappa']!='2':continue
        assert row['sign']=='-1'
        w=row['word'];t=int(row['anchor']);duration=int(row['duration'])
        pre=[];full=[];z=dense.parse(w)
        for j in range(t+duration):
            full.append(z)
            y,z=dense.step(z,-1);pre.append(y)
        roles=identify(pre[t:])
        pos=[frame(z,roles) for z in full]
        for i,cut in enumerate(pre):assert shape(pos[i])==shape(frame(cut,roles))
        A,B=shape(pos[t]); x=A[0];y=B[2]
        assert x%2==y%2==1 and duration==x+y+7 and pos[t]==pattern(x,y,0)
        assert frame(z,roles)==pattern(x,y,1)
        ready=1+max((i for i,z in enumerate(pos) if not signature(z)),default=-1)
        assert ready<=t
        valid=int(row['valid_from'])
        nambig=sum(not signature(z) for z in pos[:t])
        hist[x,y]+=1
        out.append([w,*['%d%d'%pair for pair in roles],x,y,t,valid,ready,nambig])
    assert len(out)==291
    families=[]
    for x,y in sorted(hist):
        flat={verify(x,y,k) for k in range(6)}
        assert len(flat)==1
        families.append([x,y,hist[x,y],*flat.pop()])
    def write(name,h,rows):
        with (here/name).open('w',newline='') as fh:
            writer=csv.writer(fh,lineterminator='\n')
            writer.writerow(h.split());writer.writerows(rows)
    write('positions.csv','word M U V x y anchor colour_from shape_from failures',out)
    write('families.csv','x y starts flat_A flat_B flat_A_no_I flat_B_no_I',families)
    print('Families',families)
    print('Ready at zero, later than colours, strictly before colours, latest',
          sum(r[-2]==0 for r in out),sum(r[-2]>r[-3] for r in out),
          sum(r[-2]<r[-3] for r in out),max(r[-2]for r in out))
    print('130320',next(r for r in out if r[0]=='130320'))

if __name__=='__main__':main()
