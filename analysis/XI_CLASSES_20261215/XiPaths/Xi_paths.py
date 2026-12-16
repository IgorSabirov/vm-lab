"""Python 3.10+, no dependencies. Use python3 Xi_paths.py <new_output_dir>."""
from itertools import combinations
from collections import Counter, defaultdict
from math import comb
from pathlib import Path
import sys
import csv

# Site bit set = sign reversed relative to h. Channels G+, G-, E+, E-.
H = (0, 0, 0, 0)
def detect(x):
    a,b,c,d=x
    return (a & b & ~(c|d)) | (c & d & ~(a|b))

def send(n,x,u):
    a,b,c,d=x
    return (((c<<1)&((1<<n)-1))|(c>>(n-1)), (d>>1)|((d&1)<<(n-1)),
            (a&~u)|(~b&u), (b&~u)|(~a&u))

def size(x):
    return sum(z.bit_count() for z in x)

def trace(n,x,carry=True,drop=-1):
    """B is the inherited register. Compare (field, active mask) by default."""
    seen=set()
    log=[]
    b=0
    while True:
        t=len(log)
        if t==drop or not carry:
            b=0
        u=b|detect(x)
        state=(x,u)
        if state in seen:
            return 'cycle',log
        seen.add(state)
        log.append((x,b,u))
        y=send(n,x,u)
        if y==x:
            if x==H and u==0:
                return 'blank',log
            if (u.bit_count()==2 and u>>(n//2)==(u&((1<<(n//2))-1))
                    and size(x)==2*n and u==detect(x)):
                return 'target',log
            return 'other',log
        x,b=y,u

def effective(log):
    return tuple((x,u) for x,b,u in log)

def longest(paths):
    # Different starts give distinct records. Remove records that are
    # strict suffixes of another. No spatial quotient is used.
    return [p for p in paths if not any(len(q)>len(p) and q[-len(p):]==p for q in paths)]

def census(n,k):
    hist=[defaultdict(list),defaultdict(list)]
    counts=[Counter(),Counter()]
    for seed in combinations(range(4*n),k):
        w=sum(1<<j for j in seed)
        x=tuple((w>>(i*n))&((1<<n)-1) for i in range(4))
        for mode in (0,1):
            result,log=trace(n,x,bool(mode))
            counts[mode][result]+=1
            if result=='target':
                p=effective(log)
                hist[mode][p[-1]].append(p)
    assert set(hist[0])==set(hist[1]) and len(hist[1])==n
    row=[n,k,comb(4*n,k),n]
    for mode in (0,1):
        h=hist[mode]
        c=counts[mode]
        assert sum(c.values())==comb(4*n,k)
        mult={len(v) for v in h.values()}
        lengths={tuple(sorted(len(p)-1 for p in longest(v))) for v in h.values()}
        assert len(mult)==len(lengths)==1
        paths=lengths.pop()
        per=mult.pop()
        if k==2:
            assert per==(n if mode else 1)
            assert paths==((2*n-1,) if mode else (n-1,))
        if k==4 and mode:
            assert per==n and paths==(n-1,2*n-1)
        row.extend([c['target'],per,len(paths),'/'.join(map(str,paths)),
                    c['blank'],c['cycle'],c['other']])
    return row,set(hist[1])

def reference(n,start,drop=-1):
    # Independent literal transport, no bit shifts in the transition.
    g,e=[[[(-s if start[2*l+j]&(1<<i) else s) for j,s in enumerate((1,-1))]
           for i in range(n)] for l in range(2)]
    old=set()
    for t in range(2*n+2):
        if t==drop:
            old=set()
        u=old|{i for i in range(n) if g[i][0]!=g[i][1] and g[i]==e[i][::-1]}
        x=tuple(sum(1<<i for i in range(n) if layer[i][j]!=s)
                for layer in (g,e) for j,s in enumerate((1,-1)))
        yield x,sum(1<<i for i in old),sum(1<<i for i in u)
        g,e=([[e[i-1][0],e[(i+1)%n][1]] for i in range(n)],
             [g[i][::-1] if i in u else g[i][:] for i in range(n)])
        old=u

def contrast(n,targets,out):
    for v in range(n):
        m=n//2
        a=1<<v
        p=1<<((v+m+1)%n)
        q=1<<((v+m-1)%n)
        A=(a,a,a,a)
        B=(p,q,p,q)
        logs={}
        for label,start in [('A',A),('B',B)]:
            for drop in (-1,n-1):
                result,log=trace(n,start,True,drop)
                r=list(reference(n,start,drop))
                assert r[:len(log)]==log
                assert all((x,u)==(log[-1][0],log[-1][2]) for x,b,u in r[len(log):])
                assert result==('blank' if label=='B' and drop==n-1 else 'target')
                logs[label,drop]=r
                if n==12 and v==0:
                    for t,(x,b,u) in enumerate(r):
                        out.writerow([label,drop,t,size(x),*x,b,u])
        u,w=logs['A',-1],logs['B',-1]
        assert u[n-1][0]==w[2*n-1][0] and size(u[n-1][0])==2*n
        assert u[n-1][2]==w[2*n-1][2]==a|(1<<((v+m)%n))
        assert (u[n-1][0],u[n-1][2]) in targets
        assert u[2*n]==w[2*n] and w[n-1]==(H,a,a)
        assert u[n-1][0]==logs['A',n-1][n-1][0]
        assert logs['A',n-1][-1]==u[-1] and logs['B',n-1][-1]==(H,0,0)
        assert size(w[n][0])==2 and size(u[0][0])==4
        assert [size(row[0]) for row in u[:n]]==[4]+list(range(4,2*n+1,2))
        assert [size(row[0]) for row in w[:2*n]]==[4]*(n-2)+[2,0]+list(range(2,2*n+1,2))

def main():
    if not __debug__:
        raise RuntimeError('Assertions required')
    dest=Path(sys.argv[1])
    dest.mkdir()
    with (dest/'counts.csv').open('w',newline='') as f,(dest/'n12.csv').open('w',newline='') as g:
        writer=csv.writer(f,lineterminator='\n')
        out=csv.writer(g,lineterminator='\n')
        out.writerow(['case','drop_before_step','t','changed','G_plus','G_minus','E_plus','E_minus','inherited','active'])
        writer.writerow(['n','flips','starts','common_exact_targets']+
                        [name+'_'+col for name in ('instant','latched') for col in
                         ('success','per_target','maximal_paths_per_target','path_lengths','blank','cycle','other_fixed')])
        for n in range(4,33,2):
            row,targets=census(n,2)
            contrast(n,targets,out)
            writer.writerow(row)
            if n<=12:
                row,other=census(n,4)
                assert other==targets
                writer.writerow(row)
            f.flush()
    print('PASS: enumerations, matched fixed states, suffixes, deletion, literal replay')

if __name__=='__main__':
    main()
