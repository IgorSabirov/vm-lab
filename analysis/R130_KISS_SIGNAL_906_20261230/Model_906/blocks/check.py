"""Exact comparison and isolated causal control. Run with python3 -B check.py OUT."""
import sys,csv
from itertools import product
from pathlib import Path
BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE.parent/'source'))
import dense as D
import Hybrid_906 as H
D.law='G'
alphabet='679BDEF'
def colours(m):
    return (m&1)+2*((m>>2)&1), ((m>>1)&1)+2*((m>>3)&1)
def text(z):return ''.join('%X'%m for m,i,j in z)
def eq(x,y):return len(x)==len(y) and any(y==x[k:]+x[:k] for k in range(len(x)))
def make(v):return D.parse(''.join('09'+c+'6' for c in v))
def tags(z):
    rows=[]
    for m,i,j in z:
        a,b=colours(m)
        if i is not None and i%3==1:rows.append(('A',i,str(a)))
        if j is not None and j%3==1:rows.append(('B',j,str(b)))
    return ''.join(c for _,_,c in sorted(rows))
def pred(v,s):
    d=len(v)
    a,b=zip(*(colours(int(c,16)) for c in v))
    for k in range(1,d):
        conflict=[(3*((i+s*k)%d)+1,3*i+1,3 if b[i]==1 else 12)
                  for i in range(d) if b[i]==a[(i+s*k)%d]!=3]
        if conflict:return k,sorted(conflict)
    return 0,[]
def actual(z,s,limit):
    for t in range(1,limit+1):
        u,z=D.step(z,s)
        if len(z)>limit//3*4:
            return t,sorted((i,j,m) for m,i,j in u if m in (3,12)),len(z)
        assert len(z)==(3 if (s*t)%3==2 else 4)*(limit//3)
    return 0,[],0
def run1(z,s,hit):
    u,y=D.step(z,s)
    if not hit:return y
    assert len(D.I(u))==len(u)+1 and sum(m in (3,12) for m,_,_ in u)==1
    return D.L(D.Q(u,1),1) if s==1 else u
def save(dst,name,rows):
    with (dst/name).open('w') as f:csv.writer(f,lineterminator='\n').writerows(rows)
def alltests(dst):
    table=[['d','sign','states','stable','exits','first_length_classes','single_contact_controls','excluded_delay_failures']]
    words=[['centres','sign','j','exit_time','delta','A:B:hex','single_contact_control']]
    for d in range(1,6):
        for s in (1,-1):
            n=stable=tested=0; classes=set()
            for v in product(alphabet,repeat=d):
                x=make(v)
                k,c=pred(v,s)
                t,ev,length=actual(x,s,3*d)
                assert t==(3*k+int(s==1) if k else 0) and c==ev
                if t:assert length==4*d+len(ev)
                classes.add((t,length))
                n+=1;stable+=not t
                a,b=zip(*(colours(int(i,16)) for i in v))
                one=sum(a.count(i)*b.count(i) for i in (1,2))==1
                if one:
                    y=x
                    for j in range(1,3*d+1):y=run1(y,s,j==t)
                    assert eq(x,y)
                    tested+=1
                words.append([''.join(v),s,k,s*t,len(ev),' '.join('%d:%d:%X'%q for q in ev),int(one)])
            assert stable==2*4**d+2*3**d-4*2**d+1
            table.append([d,s,n,stable,n-stable,len(classes),tested,0])
            print(*table[-1],flush=True)
    save(dst,'summary.csv',table)
    save(dst,'words.csv',words)
def causal(dst):
    base=[['sign','variant','time','length','masks','A1A4B1B4','before_I','action_skipped']]
    for s in (1,-1):
        times=[]
        for name,v,ctrl in [('reference','7D',0),('single_bit','79',0),('no_one_split','79',1)]:
            z=x=make(v)
            u=H.named(tuple(m for m,_,_ in x))
            row=[]
            for t in range(13):
                hit=ctrl and t==(3 if s==1 else 2)
                before=D.step(z,s)[0]
                if not ctrl:
                    assert H.cyclic(H.word(u))==H.cyclic(tuple(m for m,_,_ in z))
                    u=(H.step if s==1 else H.undo)(u)
                if ctrl and t==6:assert eq(z,x)
                if s==1 and t==6 and name=='single_bit':
                    assert text(z)=='3576099A' and len(z)==len(x)
                    assert z[2]==x[2] and z[6]==x[6]
                    assert tags(D.step(x,1)[1])=='1223' and tags(D.step(z,1)[1])=='3221' 
                row.append(tags(z))
                base.append([s,name,s*t,len(z),text(z),row[-1],text(before),int(hit)])
                z=run1(z,s,hit)
            times.append(row)
        first=next(j for j,(f,c) in enumerate(zip(*times[1:])) if f!=c)
        assert first==(7 if s==1 else 4)
    save(dst,'causal.csv',base)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('do not use -O')
    dest=Path(sys.argv[1]) if len(sys.argv)>1 else BASE
    dest.mkdir(exist_ok=True,parents=True)
    causal(dest);alltests(dest)
