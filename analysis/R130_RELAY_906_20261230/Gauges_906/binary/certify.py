"""Classical G, fixed independent binary readings on A; autonomous finite certificates."""
import csv
from pathlib import Path
from itertools import product
from collections import Counter
import dense
dense.law='G'
def raw(z):
    a=[None]*3
    for m,i,j in z:
        if i is not None:
            x=(m&1)+(m>>1&2);b=(m>>1&1)+(m>>2&2)
            a[i]=4*(x-1)+b
    return tuple(a)
def E(z):
    a=[]
    for k,(m,i,j)in enumerate(z):
        w,t,b=z[(k+1)%len(z)]
        if i is not None and j is not None and m!=12:
            a.append((i,j,3*((m&1)+(m>>1&2)-1)+(m>>1&1)+(m>>2&2)-1))
        if m==8 and w==4:a.append((t,j,4))
    return sorted(a)
def run(w,h):
    z=x=dense.parse(w);seq=[]
    for t in range(h):
        seq.append(x)
        _,x=dense.step(x,1)
    return seq,any(x[i:]+x[:i]==z for i in range(len(x)))
def cases(sparse):
    h=12 if sparse else 3
    Y={};X={};C={}
    for letters in product('3679BCDEF',repeat=3):
        w=('0' if sparse else '').join(letters)+('0'if sparse else '')
        seq,recur=run(w,h)
        if not recur:continue
        events=[E(z)for z in seq]
        if sparse and any(len(e)!=(3 if t%2==0 else 0)for t,e in enumerate(events)):continue
        for t,(z,e)in enumerate(zip(seq,events)):
            check=[] if sparse and t%2 else [(i,(i-(t//2 if sparse else t))%3)for i in range(3)]
            assert [(i,j)for i,j,k in e]==check
            if sparse or '3'not in w:
                assert len(z)==len(w)
                assert sorted((i,j)for m,i,j in z if i is not None and j is not None)==check
        X[w]=[raw(z)for z in seq]
        Y[w]=[tuple(k for i,j,k in e)for e in events if e]
        if '3'not in w:C[w]=Y[w]
    return X,Y,C
def compact(seq):
    a=[0]*12
    for i,r in enumerate(seq):
        for j,b in enumerate(r):a[b]|=1<<(3*i+j)
    return a
def read(mask,line):
    return sum(v for i,v in enumerate(line)if mask>>i&1)
def matrix(D):
    # Bit k*n+j denotes a collision of initial states k,j (j<k).
    table=[]
    for i in range(3):
        traces=[tuple(row[i]for row in seq)for seq in D.values()]
        masks=[]
        # Bit 8 can be fixed to zero by complementation on all simultaneous events.
        for q in range(256):
            bins={};m=0
            for k,x in enumerate(traces):
                v=sum((q>>c&1)<<t for t,c in enumerate(x))
                old=bins.get(v,0)
                m|=old<<(k*len(traces))
                bins[v]=old|(1<<k)
            masks.append(m)
        table.append(masks)
    return table
def count(T,U):
    A,B,C=T;D,F,H=U
    good=0;both=0
    abc=[Counter(zip(a,b))for a,b in zip(T,U)]
    for (a,d),p in abc[0].items():
        for (b,f),q in abc[1].items():
            x=a&b;y=d&f
            for (c,h),r in abc[2].items():
                if x&c:continue
                good+=p*q*r
                if not y&h:both+=p*q*r
    return good,both
def write(name,heads,rows):
    with open(name+'.csv','w') as f:
        t=csv.writer(f,lineterminator='\n')
        t.writerow(heads.split());t.writerows(rows)
if __name__=='__main__':
    x,y,c=cases(False);a,b,_=cases(True)
    assert (len(x),len(c),len(a))==(84,63,42)
    write('periods','word period_bound stable_set full_codes E_codes',[
        [w,len(rows),int(w in c or w in a),' '.join(''.join(format(v,'X')for v in r)for r in rows),' '.join(''.join(map(str,r))for r in Y[w])]
        for X,Y in [(x,y),(a,b)] for w,rows in X.items()])
    full=[compact(v)for v in x.values()]
    all3=[compact(map(raw,run(''.join(w),16)[0]))for w in product('3679BCDEF',repeat=3)]
    good=[]
    for q in range(4096):
        if len({read(q,z)for z in full})==84:
            assert len({read(q,z)for z in all3})==729
            assert (q>>5&1)==(q>>7&1)
            rec={read(q,compact(a[w]))for w in a if set(w)<=set('60E')}
            assert len(rec)==1
            good.append([q,q>>5&1,q>>7&1,len({read(q,compact(z))for z in a.values()})])
    assert len(good)==32
    write('fixed','mask f21 f23 classes42',good)
    sparse=matrix(b);res=[]
    for D,target in [(c,552576),(y,21617)]:
        k,n=count(matrix(D),sparse)
        assert (k,n)==(target,0)
        res.append([len(D),k,8*k,n,8*n]);print(res[-1])
    write('different','pool normalised full count_joint_normalised count_joint',res)
