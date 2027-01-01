"""A1-A3. Replay through the same transition matrix as XiSnow. No imports of the old program."""
import csv,itertools as it,sys,collections as c
from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache
old=Path(sys.argv[1]);D=Path(sys.argv[2]);D.mkdir(parents=True,exist_ok=True)
def writer(key,fields):
    f=(D/(key+'.csv')).open('w',newline='')
    w=csv.writer(f);w.writerow(fields.split());return f,w
def pack(a):return ' '.join(map(str,a))
def enc(x):return ''.join('+' if i>0 else '-' for i in x)
def index(n):
    return [(l,i,s) for l in [0,1] for i in range(n) for s in (1,-1)]
@lru_cache(maxsize=40000)
def pred(n,B):
    table=[-1]*(4*n)
    for l,i,s in index(n):
        j=(i+s)%n if l else i
        r=-s if (not l and B>>i&1) else s
        table[(1-l)*2*n+2*j+(r<0)]=l*2*n+2*i+(s<0)
    assert -1 not in table
    return tuple(table)
def step(n,B,x):return tuple(x[i] for i in pred(n,B))
def delta(x,y):return sum(a!=b for a,b in zip(x,y))
def fire(n,B,x):
    return [i for i in range(n) if not (B>>i&1) and x[2*i]!=x[2*i+1] and x[2*i]==x[2*n+2*i+1] and x[2*i+1]==x[2*n+2*i]]
def gaps(n,B):return [b-a for a,b in zip(B,B[1:]+[n+B[0]])]
def d(n,B):return sum(t*t for t in gaps(n,B))-Q(n*n,len(B))
def F(n,B):
    g=gaps(n,B)
    if any(t%2 for t in g):return None
    return sorted((j+t//2)%n for j,t in zip(B,g))
def A1():
    f,w=writer('A1','n v t single_D m moving changed_E visible nonincreasing_locations local_D_locations true_lock_locations')
    cases=count=hits=0
    for n in range(3,33):
        h=(1,-1)*(2*n)
        for v in range(n):
            cases+=1;x=h
            allowed=[i for i in range(n) if i!=v and d(n,sorted([i,v]))<=d(n,[v])]
            assert allowed==([] if n%2 else [(v+n//2)%n])
            for t in range(4*n):
                y=step(n,1<<v,x)
                loc=[i for i in range(n) if x[2*n+2*i:2*n+2*i+2]!=y[2*n+2*i:2*n+2*i+2]]
                local=[i for i in loc if i in allowed]
                true=[i for i in range(n) if i!=v and step(n,(1<<v)|(1<<i),x)==x]
                assert local==true==([] if n%2 or t not in (n,3*n) else [(v+n//2)%n])
                m=delta(x,h);moving=delta(x,y)
                assert m==2*min(t,4*n-t) and moving==2
                vis=int(any(a==b for a,b in zip(x[::2],x[1::2])))
                if true:assert vis
                w.writerow([n,v,t,0,m,moving,pack(loc),vis,pack(allowed),pack(local),pack(true)])
                hits+=bool(true);count+=1;x=y
            assert x==h
    f.close();print('A1',cases,count,hits)
def A2():
    f,w=writer('A2','n mask initial gaps fixed times steps_D D_rises f_until defined_iterations')
    z=c.Counter()
    for row in csv.DictReader((old/'runs/results/X1.csv').open()):
        n=int(row['n']);B=list(map(int,row['start'].split()));mask=int(row['mask'])
        x=(1,-1)*(2*n);events=[];tr=[d(n,B)];ts=[0];q=B[:]
        for t in range(2*n+1):
            J=fire(n,mask,x)
            if J:
                mask+=sum(1<<i for i in J);q=sorted(q+J)
                events.extend(str(t)+':'+str(i) for i in J);ts.append(t);tr.append(d(n,q))
            if t<2*n:x=step(n,mask,x)
        assert pack(events)==row['events'] and enc(x)==row['state_at_2n']
        g=gaps(n,B);fixed=all(i%2==0 for i in g)
        if fixed:assert tr[-1]==tr[0]/2
        history=set();p=B;steps=0
        while p and tuple(p) not in history:
            history.add(tuple(p));p=F(n,p)
            if p:steps+=1
        infinite=bool(p)
        uniform=len(set(g))==1
        alt=len(g)%2==0 and all(g[j]==g[j-2] for j in range(len(g))) and sum(g[:2])%4==0
        assert infinite==(fixed and (uniform or alt))
        rising=any(b>a for a,b in zip(tr,tr[1:]))
        z['total']+=1;z['fixed']+=fixed;z['rise_if_fixed']+=fixed and rising
        z['infinite']+=infinite;z['transient_infinite']+=infinite and not uniform
        if fixed and not infinite:z['ends_after_'+str(steps)]+=1
        w.writerow([n,row['mask'],pack(B),pack(g),int(fixed),pack(ts),pack(tr),int(rising),'cycle' if infinite else 'stops',steps])
    f.close();print('A2',z)
def A3():
    f,w=writer('A3','n seed_count flipped events final_H final_m nonzero_projection gates_without_rule m_without_rule cleared_H last_state')
    fp,wp=writer('counts','n attempts one_flip_hits two_flip_total balanced_pairs first_latch two_latches fixed_two_latches')
    for n in range(3,17):
        h=(1,-1)*(2*n);stat=c.Counter()
        for m in (0,1,2):
            for seed in it.combinations(range(4*n),m):
                x=tuple(-v if j in seed else v for j,v in enumerate(h));free=x
                mask=0;events=[]
                for t in range(4*n+1):
                    J=fire(n,mask,x);events.extend(str(t)+':'+str(i) for i in J)
                    mask+=sum(1<<j for j in J)
                    if t<4*n:x=step(n,mask,x);free=step(n,0,free)
                H=delta(step(n,mask,x),x);active=delta(h,x);released=delta(x,step(n,0,x))
                assert delta(free,h)==m
                vis=int(any(a==b for a,b in zip(x[::2],x[1::2])))
                w.writerow([n,m,pack(seed),pack(events),H,active,vis,0,m,released,enc(x)])
                stat['tot']+=1;stat['single']+=(m==1 and bool(events))
                stat['dual']+=m==2;stat['balanced']+=m==2 and seed[0]%2!=seed[1]%2
                stat['first']+=bool(events);stat['second']+=len(events)==2;stat['fixed']+=len(events)==2 and H==0
        line=[n,*[stat[k] for k in 'tot single dual balanced first second fixed'.split()]]
        wp.writerow(line);print('A3',*line)
    f.close();fp.close()
if __name__=='__main__':A1();A2();A3()
