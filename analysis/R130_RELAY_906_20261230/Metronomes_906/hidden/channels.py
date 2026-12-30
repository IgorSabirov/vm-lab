from itertools import product
from collections import Counter
from pathlib import Path
import csv,sys
def start(chars):
    return [(u,v) for i,c in enumerate(chars) for u,v in [
        ((5*i,1),None),((5*i+1,c[0]),None),((5*i+2,c[1]),None),((5*i+3,3),(2*i,1)),((5*i+4,1),(2*i+1,3))]]
choices=tuple(product([1,3],repeat=2))
def label(chars):return ''.join('1'+''.join('1' if j==1 else '5' for j in c)+'7B' for c in chars)
def colour(z,M,s):
    def update(u,hit):
        if u is None:return None
        i,c=u
        if hit and M in 'VG':return i,(c+s-1)%3+1
        if (M in 'YS' if hit else M in 'XSG'):return i,(3-c if c<3 else 3)
        return u
    return [(update(a,b is not None),update(b,a is not None))for a,b in z]
def shift(z,s):
    return list(zip(([a for a,b in z][s:]+[a for a,b in z][:s]),[b for a,b in z]))
def geometry(z,s):
    w=[]; moves={}; meet={};E=set()
    before=[]
    for k,(a,b) in enumerate(z):
        if a and b:
            meet[a[0],b[0]]=a[1],b[1]
            if a[1]==b[1] and a[1]!=3:
                moves[a[0],b[0]]=a[1]
                w+=([(a,None),(None,b)] if a[1]==1 else [(None,b),(a,None)])
                if a[1]==(1 if s>0 else 2):E.add((a[0],b[0]))
                continue
        w.append((a,b))
        before.append(len(w)-1)
    # Only join old singles; children of splits have been processed.
    gone=set();eligible=set(before)
    for k in before:
        i=(k+1)%len(w)
        if i not in eligible or k in gone or i in gone: continue
        a,b=w[k]; x,y=w[i]
        if a and not b and not x and y and a[1]==y[1]==1:
            moves[a[0],y[0]]=-1; w[k]=(a,y); gone.add(i)
            if s<0:E.add((a[0],y[0]))
        elif not a and b and x and not y and b[1]==x[1]==2:
            moves[x[0],b[0]]=-2; w[k]=(x,b);gone.add(i)
            if s>0:E.add((x[0],b[0]))
    E.update(set(meet)-set(moves))
    return [v for i,v in enumerate(w)if i not in gone],tuple(sorted(E)),moves,meet
def run(chars,M,s,t):
    z=start(chars)
    for r in range(1,t+1):
        u=z if s>0 else shift(colour(z,M,s),s)
        z,E,m,b=geometry(u,s)
        if s>0:z=colour(shift(z,s),M,s)
        yield r,E,m,b,z
def tr(z,i):
 return [((x[0]+5*i,x[1]) if x else None,(y[0]+2*i,y[1]) if y else None) for x,y in z]
def calc(M,s,t):
 lo=hi=0
 Z={(c,):start([c]) for c in choices}
 for r in range(1,t+1):
    out={}
    for seed in product(choices,repeat=hi-lo+3):
        l=tr(Z[seed[:-2]],-1); c=Z[seed[1:-1]];u=tr(Z[seed[2:]],1)
        assert min(len(l),len(u),len(c))>=3
        z=l+c+u
        if s<0:z=shift(colour(z,M,s),s)
        left=len(l);right=left+len(c)
        zz=z[left:right]
        def merge(i):
            a,b=z[i-1];x,y=z[i]
            return (a and not b and not x and y and a[1]==y[1]==1) or (not a and b and x and not y and b[1]==x[1]==2)
        assert not (merge(left) or merge(right))
        v,E,m,b=geometry(zz+[(None,None)],s); v=v[:-1]
        if s>0:
            assert not merge(right+1)
            f=z[right]
            if f[0] and f[1] and f[0][1]==f[1][1]==2:f=(None,f[1])
            v=colour(shift(v+[f],s)[:-1],M,s)
        out[seed]=(v,E)
    low=lo-1;high=hi+1
    def project(Z,lo,hi,idx):
        Z={a:v[idx]for a,v in Z.items()}
        if len(next(iter(Z)))>1:
            while lo<hi:
                new={k[1:]:v for k,v in Z.items()}
                if not all(new[k[1:]]==v for k,v in Z.items()):break
                Z=new;lo+=1
            while lo<hi:
                new={k[:-1]:v for k,v in Z.items()}
                if not all(new[k[:-1]]==v for k,v in Z.items()):break
                Z=new;hi-=1
        return Z,lo,hi
    Z,lo,hi=project(out,low,high,0)
    e,a,b=project(out,low,high,1)
    assert all(j in [0,1] for es in e.values() for i,j in es)
    assert all([x[1][0] for x in v if x[1]]==[0,1] for v in Z.values())
    if M in "FV" and s<0 and r==8:
        for key,v in Z.items():
            j=next(i for i,(A,B) in enumerate(v) if B and B[0]==0)
            assert j>=1 and v[j-1][0] and v[j-1][0][1]==1 and v[j-1][1] is None
            assert v[j]==(None,(0,1)) and v[j+1][0] is None and v[j+1][1][0]==1
            if j+2<len(v):assert v[j+2]==(None,None)
            else:assert all(w[0]==(None,None)for w in Z.values())
    yield a,b,e
# descriptor (first bit, displacement of second bit, second bit visible when first=gate)
# gate 0 = never, 2 = always. None = no bits.
def mode(M,s,r):
    if s>0:
        return {
            'F':None if r<11 else (0,0,0 if r==11 else 3 if r==12 else 2),
            'Y':None if r<11 else (0,0,0),
            'V':None if r<3 else (0,0,0 if r<8 else 1),
            'X':None if r<12 else (1,1,0 if r<18 else 3 if r==18 else 2),
            'S':None if r<6 else (0,0,0 if r<8 else 1 if r<14 else 2),
            'G':None}[M]
    return {
        'F':(1,0,0 if r==1 else 3),
        'Y':None if r<2 else (0,-1,0 if r<6 else 3),
        'V':None,
        'X':None if r<2 else (0,-1,0 if r<6 else 3 if r<8 else 2),
        'S':None if r<2 else (0,0,0 if r<3 else 3 if r==3 else 2),
        'G':None if r<2 else (1,0,0 if r<4 else 1 if r<8 else 2)}[M]
def verify(data,mode):
    if mode is None:
        assert all(len(set(v.values()))==1 for _,_,v in data)
        return 1,0
    idx,off,gate=mode
    def k(x,y):return x,(y if gate in (2,x) else 0)
    classes=Counter(k(x,y)for x,y in choices)
    signatures={key:[]for key in classes}
    for t,(lo,hi,e) in enumerate(data,1):
        # Disjoint input pairs indexed by i = first-bit source.
        left=min(lo,lo-off);right=max(hi,hi-off)
        rows=[]
        for v in product(choices,repeat=right-left+1):
            x={i:a for i,(a,b)in enumerate(v,left)}
            y={i+off:b for i,(a,b)in enumerate(v,left)}
            inp=tuple((x[i],y[i])[::(1 if idx==0 else -1)] for i in range(lo,hi+1))
            rows.append((tuple(k(*w)for w in v),e[inp]))
        repeated={}
        for descriptors,events in rows:
            assert repeated.setdefault(descriptors,events)==events
        # Decode using B label and A label modulo 5; even a one-tile ring suffices.
        for h in range(left,right+1):
            for a,b in product(range(5),range(2)):
                f={}
                for ds,ev in rows:
                    obs=any(i%5==a and j==b for i,j in ev)
                    if f.setdefault(ds[h-left],obs)!=obs:break
                else:
                    if len(set(f.values()))>1:
                        for key in classes:signatures[key].append(int(f[key]))
    assert len({tuple(a)for a in signatures.values()})==len(classes)
    assert sorted(classes.values()) in ([4],[2,2],[1,1,2],[1,1,1,1])
    return len(classes),{1:0,2:1,3:1.5,4:2}[len(classes)]
def main(path):
    with (path/'profile.csv').open('w',newline='')as f,(path/'local.csv').open('w',newline='')as g:
        p=csv.writer(f,lineterminator='\n');l=csv.writer(g,lineterminator='\n')
        p.writerow('map sign step classes_base bits_per_tile first offset gate'.split())
        l.writerow('map sign step lo hi tiles E_relative'.split())
        for M,s in product('FYVXSG',(1,-1)):
            n={'F':13,'Y':11,'V':8,'X':19,'S':14,'G':8}[M] if s==1 else 8
            allrows=list(calc(M,s,n))
            for r,(lo,hi,e) in enumerate(allrows,1):
                D=mode(M,s,r)
                count,bits=verify(allrows[:r],D)
                p.writerow((M,s,r,count,bits,*(D or ('','',''))))
                for seed,ev in sorted(e.items()):l.writerow((M,s,r,lo,hi,label(seed),ev))
            for d in range(1,5):
                for seq in product(choices,repeat=d):
                    for r,E,m,b,z in run(seq,M,s,n):
                        lo,hi,e=allrows[r-1]
                        predicted=tuple(sorted(((a+5*i)%(5*d),j+2*i) for i in range(d)
                            for a,j in e[tuple(seq[(i+h)%d]for h in range(lo,hi+1))]))
                        assert E==predicted
            print(M,s,n,'OK')
if __name__=='__main__':
    assert __debug__
    dest=Path(sys.argv[1]) if len(sys.argv)>1 else Path('.')
    dest.mkdir(exist_ok=True,parents=True)
    main(dest)
