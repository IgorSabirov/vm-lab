"""Anonymous equality detector, its minimum support and checks outside the 49 starts."""
from itertools import product,permutations
from collections import Counter
from pathlib import Path
import csv,sys
OUT=Path(__file__).resolve().parent
sys.dont_write_bytecode=True
sys.path.insert(0,str(OUT.parents[0]/'source'))
import dense as D
D.law='G'
if not __debug__:raise ValueError('use assertions')

def frame(z):
    return tuple(((m&1)+((m>>1)&2),((m>>1)&1)+((m>>2)&2)) for m,a,b in z)

def windows(v,k):
    return [(v*3)[i:i+k] for i in range(len(v))]

def marked(w):
    a,*mid,c=w
    if not all(a) or a!=c[::-1]:return False
    r=mid[0][1]
    if not r or mid not in ([(r,r)],[(0,r),(r,0)]):return False
    return len({*a,r})==2

def signal(z):
    return sum(marked(w) for k in (3,4) for w in windows(z,k))

def signature(w):
    code={0:0}
    return tuple(code.setdefault(c,len(code)) for p in w for c in p)

def gamma(w):
    x=''.join(str(int(a>0)+2*int(b>0)) for a,b in w)
    return min(x[i:]+x[:i] for i in range(len(x)))

def centers(z):
    colours={}
    for (a,b),(_,j,k) in zip(frame(z),z):
        if j is not None and j%3==1:colours[0,j]=a
        if k is not None and k%3==1:colours[1,k]=b
    return tuple(colours[i] for i in sorted(colours))

def expected(c,t):
    return tuple(1+(v-1+t)%3 for v in c)

def write(f,rows):
    with (OUT/f).open('w') as h:
        writer=csv.DictWriter(h,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

def check():
    records=[];summary=[];widths=[]
    for d in (2,3,4):
        for s in (1,-1):
            counter=Counter()
            initial={}
            times=[0,1,2,3,4]
            for w in map(''.join,product('679BDEF',repeat=d)):
                z=D.parse(''.join('09'+c+'6' for c in w))
                old=centers(z)
                h={0:frame(z)}
                for t in range(1,47):
                    z=D.step(z,s)[1]
                    if t<5:h[t]=frame(z)
                    if t==23:agree23=(centers(z)==expected(old,s*t))
                agree46=(centers(z)==expected(old,s*46))
                hits=signal(h[1])
                extra=len(h[4 if s>0 else 3])-4*d
                assert hits==extra
                counter[bool(hits),agree46]+=1
                if d==2:
                    assert bool(hits)!=agree46
                    if s<0:assert agree23
                    for p in permutations((1,2,3)):
                        f=(0,)+p
                        assert signal(tuple((f[a],f[b]) for a,b in h[1]))==hits
                    initial[w]=h,not agree46
                records.append(dict(d=d,centres=w,sign=s,sensor=hits,excess=extra,
                                    phase23=int(agree23),phase46=int(agree46),gamma1=gamma(h[1])))
            summary.append(dict(d=d,sign=s,inputs=7**d,quiet_agree=counter[False,True],
                                quiet_fail=counter[False,False],signal_agree=counter[True,True],
                                signal_fail=counter[True,False]))
            if d==2:
                for j in times:
                    for r in range(1,6):
                        patterns={w:{signature(z)for z in windows(h[j],r)} for w,(h,b) in initial.items()}
                        good=set.union(*(patterns[w] for w,(h,b) in initial.items() if not b))
                        unseen=[w for w,(h,b) in initial.items() if b and patterns[w]<=good]
                        widths.append(dict(sign=s,time=s*j,width=r,patterns=len(set.union(*patterns.values())),
                                      missed=len(unseen),missed_inputs=' '.join(unseen),
                                      different_lengths=len({len(h[j])for h,_ in initial.values()}),
                                      different_geometry=len({gamma(h[j])for h,_ in initial.values()})))
                        if not unseen:break
                    else:assert False
                    if j==1:assert r==(4 if s==1 else 3)
    write('trials.csv',records);write('summary.csv',summary);write('widths.csv',widths)
    print(summary)
if __name__=='__main__':check()
