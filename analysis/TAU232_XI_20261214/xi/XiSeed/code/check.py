"""Reference with front positions and modular collision times. Does not import tests.py."""
import csv,sys,collections as c
from pathlib import Path
from fractions import Fraction as Q
D=Path(sys.argv[1])
def read(name):
    with (D/(name+'.csv')).open() as f:yield from csv.DictReader(f)
def string(a):return ' '.join(map(str,a))
def fields(n,v,t):
    t%=4*n
    g=(-1 if t>=2*n else 1);t%=2*n
    return [s*g*(-1 if ((j-v)*s-(1-l))%n<(t+l)//2 else 1) for l in (0,1) for j in range(n) for s in (1,-1)]
def marker(key,row,old,new):
    assert old==new,(key,row,old,new)
    stats[key]+=1
    saved.writerow([key,row,old,new,0,0,'pass'])
def dots(n,S):
    r=sorted(S)
    return [b-a for a,b in zip(r,r[1:]+[r[0]+n])]
def geom(n,S):
    g=dots(n,S);k=len(S)
    return Q(sum((k*x-n)**2 for x in g),k*k)
def verify1():
    for r in read('A1'):
        n,v,t=[int(r[k]) for k in ('n','v','t')]
        j=t//2;places=[] if t%2 else sorted({(v+j)%n,(v-j)%n})
        antip=[] if n%2 else [(v+n//2)%n]
        hit=antip if t in [n,3*n] else []
        field=fields(n,v,t);count=sum(x!=(-1)**i for i,x in enumerate(field))
        vis=int(any(x+y for x,y in zip(field[::2],field[1::2])))
        old='|'.join(r[k] for k in 'single_D m moving changed_E visible nonincreasing_locations local_D_locations true_lock_locations'.split())
        new='|'.join(map(str,[0,count,2,string(places),vis,string(antip),string(hit),string(hit)]))
        marker('A1',(n,v,t),old,new)
def verify2():
    for r in read('A2'):
        n=int(r['n']);S=list(map(int,r['initial'].split()));g=dots(n,S)
        aug=c.defaultdict(list)
        for i,d in zip(S,g):
            if d%2==0:aug[d].append((i+d//2)%n)
        q=S[:];tr=[geom(n,q)]
        for t in sorted(aug):
            q.extend(aug[t]);tr.append(geom(n,q))
        alt=all(a%2==0 for a in g) and all(x==g[(i-2)%len(g)] for i,x in enumerate(g)) and (g[0]+g[-1])%4==0
        old='|'.join(r[k] for k in 'times steps_D f_until'.split())
        new='|'.join([string([0]+sorted(aug)),string(tr),'cycle' if alt else 'stops'])
        marker('A2',(n,r['mask']),old,new)
def verify3():
    finals=c.defaultdict(lambda:c.defaultdict(list));blind=c.defaultdict(c.Counter)
    for r in read('A3'):
        n=int(r['n']);z=list(map(int,r['flipped'].split()))
        choices=[];ev=[];m=len(z)
        F=[(-1)**(i%2+(i in z)) for i in range(4*n)]
        if m==2 and z[0]%2!=z[1]%2 and z[0]//(2*n)==z[1]//(2*n):
            a,b=sorted(z,key=lambda x:x%2)
            l=a//(2*n);i=(a//2)%n;j=(b//2)%n
            for v in range(n):
                if (2*v-i-j)%n==0:
                    for p in (0,1):
                        t=(2*v+p-2*i-l)%(2*n)
                        choices.append((t,v,p))
        if choices:
            t,v,p=min(choices);ev=[(t,v)]
            if n%2==0:
                tau=t+n+1-2*p;other=(v+n//2)%n;ev.append((tau,other))
                F=fields(n,v,n)
                K=(v,tuple(F));finals[n][K].append(tau)
                blind[n][tuple(sorted((v,other)))]+=1
            else:F=fields(n,v,4*n-t+2*p-1)
        # Count sign changes on each directed path without using a transition table.
        def broken(Y,active):
            edges=0
            for i in range(n):
                for b in range(2):
                    edges+=Y[2*i+b]!=Y[2*n+2*i+(b^(i in active))]
                    edges+=Y[2*n+2*i+b]!=Y[2*((i+1-2*b)%n)+b]
            return edges
        active={v for t,v in ev}
        assert not ev or m==2
        if len(ev)==2:assert broken(F,active)==0 and broken(F,set())==4
        expected=[string(f'{t}:{v}' for t,v in ev),broken(F,active),sum(val!=(-1)**i for i,val in enumerate(F)),int(any(x+y for x,y in zip(F[::2],F[1::2]))),0,m,broken(F,set()),''.join('+' if x>0 else '-' for x in F)]
        val='|'.join(r[k] for k in 'events final_H final_m nonzero_projection gates_without_rule m_without_rule cleared_H last_state'.split())
        marker('A3',(n,z),val,'|'.join(map(str,expected)))
    with open(D/'A5.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow('n seeds states preimages_per_state gate_sets preimages_gates by_state_and_time possible_completion_times'.split())
        for n,Z in finals.items():
            assert len(Z)==n and len(blind[n])==n//2 and set(blind[n].values())=={2*n}
            for tau in Z.values():assert sorted(tau)==[n-1]+list(range(n+1,2*n))
            w.writerow([n,n*n,len(Z),n,len(blind[n]),2*n,1,string(sorted(tau))])
stats=c.Counter()
with (D/'comparison.csv').open('w',newline='') as f:
    saved=csv.writer(f);saved.writerow('claim_id key direct independent absolute_error tolerance status'.split())
    verify1();verify2();verify3()
print(stats)
