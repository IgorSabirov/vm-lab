"""Direct forward movement. No linear algebra, no observability imports."""
from itertools import product
from collections import Counter
import csv,sys,math
from pathlib import Path
D=Path(sys.argv[1]);D.mkdir(exist_ok=True,parents=True)
def step(x,B):
    n=len(x)//2
    return tuple((x[n+(i-1)%n][0],x[n+(i+1)%n][1]) for i in range(n))+tuple(a[::-1] if i in B else a for i,a in enumerate(x[:n]))
def pi(x): return tuple(a+b for a,b in x)
def start(data): return tuple((a,-a) for a in data)
def history(data,B,T=6):
    x=start(data);series=[]
    for _ in range(T):
        x=step(x,B);series.append(pi(x))
    return series
with (D/'counts.csv').open('w',newline='') as f, (D/'square.csv').open('w',newline='') as sf:
    w=csv.writer(f);w.writerow(['n','tests','inputs','output','distinct','min_preimage','max_preimage'])
    sw=csv.writer(sf);sw.writerow(['h','z1_to_6','abs1_to_6','first_nonzero'])
    for n in range(3,8):
        for alltests in ([False,True] if n==4 else [False]):
            ms=[{i for i in range(n) if m>>i&1} for m in range(2**n)] if alltests else [{0}]
            C={s:Counter() for s in ['signed6','abs2','abs6','first','ever']}
            for h in product((-1,1),repeat=2*n):
                zs=[history(h,b) for b in ms]
                flat=[a for z in zs for y in z for a in y]
                signed=bytes(a+2 for a in flat)
                mag=bytes(abs(a) for a in flat)
                mag2=bytes(abs(a) for z in zs for y in z[:2] for a in y)
                first=tuple(next((i for i,y in enumerate(z,1) if any(y)),0) for z in zs)
                for label,a in zip(C,(signed,mag2,mag,first,any(first))): C[label][a]+=1
                if n==4 and not alltests:
                    sw.writerow([''.join('+' if a>0 else '-' for a in h),''.join({-2:'-',0:'0',2:'+'}[a] for a in flat),''.join('1' if a else '0' for a in flat),first[0]])
            for label,c in C.items():
                lo,hi=min(c.values()),max(c.values());w.writerow([n,len(ms),4**n,label,len(c),lo,hi])
                if label!='first':
                    target={'signed6':1,'abs2':4**math.gcd(n,2),'abs6':4**math.gcd(n,2),'ever':4**n}[label]
                    assert lo==hi==target
print('All sign preparations enumerated, n=3..7. Multiplicities match.')
def simulate(h,B,on,T):
    n=len(h)//2;x=start(h);B=set(B);res=[]
    for t in range(T+1):
        if on:B.update(i for i in range(n) if x[i]==x[i+n][::-1] and x[i][0]!=x[i][1])
        res.append((x,tuple(sorted(B)),pi(x)))
        x=step(x,B)
    return res
def field(x):return ''.join('+' if a>0 else '-' for p in x for a in p)
def flash(r):return next((t for t,(_,_,z) in enumerate(r) if any(z)),0)
with (D/'memory.csv').open('w',newline='') as f,(D/'trace12.csv').open('w',newline='') as tf:
    w=csv.writer(f);w.writerow(['n','v','layer','first_visible','second_switch','first_fixed_on','fixed_off_at_end','same_as_background_at_1','identified_from_first_response','final_field'])
    tw=csv.writer(tf);tw.writerow(['case','t','sites','field','G_projection','E_projection'])
    k=0
    for n in range(4,33,2):
        h=[1]*(2*n);T=n+3
        quiet=simulate(h,[],True,T)
        assert flash(quiet)==0 and len(set(quiet))==1
        for v in range(n):
            end=set()
            for j,l in enumerate(('G','E')):
                a=h.copy();a[v+j*n]=-1
                on=simulate(a,[],True,T);off=simulate(a,[],False,T)
                t=flash(on);s=next(i for i,(_,B,_) in enumerate(on) if len(B)==2)
                fixed=next(i for i in range(T) if on[i]==on[i+1])
                z=on[t][2]
                found=(z.index(2)+1)%n
                assert z[(v+1)%n]==-2 and sum(map(abs,z))==4 and found==v
                assert (t,s,fixed)==(3-2*j,n+1-2*j,n+1-2*j)
                assert set(on[-1][1])=={v,(v+n//2)%n} and off[-1]!=off[-2]
                if j==0:
                    assert on[1][0]==quiet[1][0] and on[1][1]==(v,)
                    assert on[1:]==simulate(h,[v],True,T-1)
                end.add(on[-1])
                w.writerow([n,v,l,t,s,fixed,int(off[-1]==off[-2]),int(on[1][0]==quiet[1][0]),found,field(on[-1][0])])
                k+=1
                if n==12 and v==0:
                    for label,tr in [(l,on),(l+'_off',off)]+([('quiet',quiet)] if j==0 else []):
                        for i,(x,B,y) in enumerate(tr):
                            tw.writerow([label,i,' '.join(map(str,B)),field(x),' '.join(map(str,y[:n])),' '.join(map(str,y[n:]))])
            assert len(end)==1
print('Switch memory:',k,'runs plus controls. Address decoded in all cases.')
