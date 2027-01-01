"""Independent R130 name check and direct physical triple ring (no sheet shifts)."""
import sys,csv,itertools
from pathlib import Path
from collections import Counter,defaultdict
from model import r,inverse
base=Path(__file__).resolve().parents[1];root=Path(sys.argv[1])
MASK=(1<<64)-1
def h(n):
    if n[0]=='atom':return n[1]+1
    return (97*{'l':1,'r':2,'v':3}[n[0]]+1000003*h(n[1])+(1000033*h(n[2]) if n[0]=='v' else 0))&MASK
def hashes(x):
    a=b=0
    for u,s in x:
        a=(a*65599+s+1)&MASK;b=(b*65599+h(u))&MASK
    return a,b
def event_lookup(z,eps):
    n=len(z)
    for i,s in enumerate(z):
        for lane,sg in enumerate(eps):
            a=2*lane+(sg<0);b=2*lane+(sg>0)
            if s==3<<(lane*2):yield (i,a,i,b,s)
            if s==1<<a and z[(i+1)%n]==1<<b:yield (i,a,(i+1)%n,b,-(3<<(2*lane)))
def expanded(w,k,side,steps,copies=3):
    # Individual bits move by preserving their lane order at contact and reindexing
    # at free transfer. Work on an actual larger ring, never infer the move
    # from the estimated period or a presumed direction of the arrow.
    eps=(1,-1) if k=='X' else (1,)
    lanes=range(2*len(eps))
    z=tuple(w)*copies
    total=sum(a.bit_count() for a in w)
    ids=iter(range(total*copies))
    tags={(i,j):next(ids) for i,s in enumerate(z) for j in lanes if s&(1<<j)}
    def contact(z,tags):
        seam=any(i>j for i,_,j,_,_ in event_lookup(z,eps))
        newword=r.word(r.interact(r.named(z),eps))
        nt={}
        for j in lanes:
            items=[tags[(i+int(seam))%len(z),j] for i in range(len(z)) if ((i+int(seam))%len(z),j) in tags]
            places=[(i,j) for i,s in enumerate(newword) if s&(1<<j)]
            assert len(places)==len(items)
            nt.update(zip(places,items))
        return newword,nt
    if side<0:z,tags=contact(z,tags)
    ans=Counter()
    for t in range(steps+1):
        for i,a,j,b,v in event_lookup(z,eps):
            u0,u1=tags[i,a],tags[j,b]
            sheet0,t0=divmod(u0,total);sheet1,t1=divmod(u1,total)
            if t0>t1:sheet0,sheet1,t0,t1=sheet1,sheet0,t1,t0
            ans[side,t,t0+1,t1+1,(sheet0-sheet1)%copies,v]+=1
        if t==steps:break
        z,tags=contact(z,tags)
        is_plus=(k in 'ABX') if (side>0 or k in 'BC') else (k not in 'AX')
        flip=k in 'BC'
        tags={((i-int((j%2==0)==is_plus))%len(z),j^int(flip)):atom for (i,j),atom in tags.items()}
        assert len(tags)==total*copies
        zz=[0]*len(z)
        for i,j in tags:zz[i]|=1<<j
        z=tuple(zz)
    return ans
def selected(block,i,k,w,T):
    if block=='enum':return T if len(w)<=4 else 0
    if block=='enumX':return T if len(w)<=2 else 0
    if block=='r131':return min(T,160)
    if block=='probes':return T if len(w) in (4,6,32) else 0
    if block in ['pairs','symm','sample']:return min(T,40) if i%9==0 else 0
    if block.startswith('main'):return 5
    return 0
if __name__=='__main__':
    with (root/'checks/native_comparison.csv').open('w',newline='') as out:
        table=csv.writer(out);table.writerow(['case','T','named_frames','inverse_count','base_events','three_cover_events','rotated','errors'])
        for file in sorted((base/'design').glob('*.txt')):
            bl=file.stem; keep={}
            for i,line in enumerate(file.read_text().splitlines()):
                idx,k,w,t,_=line.split();n=selected(bl,i,k,w,int(t))
                if n:keep[idx]=(k,tuple(int(a,16) for a in w),n)
            fset=defaultdict(dict);eset=defaultdict(Counter)
            with (root/'run'/bl/'frames.csv').open() as f:
                for a in csv.DictReader(f):
                    idx=a['case']
                    if idx in keep and int(a['t'])<=keep[idx][2]:
                        fset[idx][int(a['ray']),int(a['t'])]=int(a['bits_hash']),int(a['names_hash'])
            with (root/'run'/bl/'events.csv').open() as f:
                for row in f:
                    idx=row.partition(',')[0]
                    if idx in keep:
                        _,side,t,x,y,d,v,p=row.strip().split(',')
                        if int(t)<=keep[idx][2]:eset[idx][int(side),int(t),int(x),int(y),int(d)%3,int(v)]+=3
            for idx,(k,w,T) in keep.items():
                got=Counter();checked=0;rot=0
                for side in (1,-1):
                    x=r.named(w);eps=(1,-1) if k=='X' else (1,)
                    if side<0:x=r.interact(x,eps)
                    init=x
                    for t in range(T+1):
                        if (side,t) in fset[idx]:
                            if hashes(x)!=fset[idx][side,t]:
                                assert any(hashes(x[i:]+x[:i])==fset[idx][side,t] for i in range(1,len(x))),(idx,side,t)
                                rot+=1
                            checked+=1
                        if t<T:
                            x=inverse(k,x) if side>0 else r.interact(inverse(k,r.interact(x,eps),True),eps)
                    for _ in range(T):
                        x=inverse(k,x,True) if side>0 else r.interact(inverse(k,r.interact(x,eps)),eps)
                    assert r.equal(x,init),(idx,side)
                    got+=expanded(w,k,side,T)
                assert got==eset[idx],(idx,(got-eset[idx]).most_common(3),(eset[idx]-got).most_common(3))
                assert checked==len(fset[idx])
                table.writerow([idx,T,checked,2,sum(got.values())//3,sum(got.values()),rot,0])
            print(bl,len(keep),flush=True)
