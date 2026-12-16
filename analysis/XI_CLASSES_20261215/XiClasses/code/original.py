# Reformatting of the two user tests. Added repeat check, no fallback to last state.
import itertools as it, csv,io,zipfile
from collections import Counter
labels=['--','-+','+-','++']; swap=(0,2,1,3)
def local(x):
    g,e=x
    return frozenset(i for i,(a,b) in enumerate(zip(g,e)) if a in (1,2) and a+b==3)
def send(x,b):
    g,e=x
    gp=tuple((i&2)+(j&1) for i,j in zip(e[-1:]+e[:-1],e[1:]+e[:1]))
    ep=tuple(swap[a] if i in b else a for i,a in enumerate(g))
    return gp,ep
def obs(x):return tuple(''.join('-00+'[v] for v in a) for a in x)
def show(x):return tuple(''.join(labels[i] for i in a) for a in x)
def evolve(x,cap=None):
    b=frozenset();seen={};steps=0
    while (x,b) not in seen:
        if cap is not None and steps>=cap:raise RuntimeError(('unfinished',cap,x,b))
        seen[x,b]=steps
        b=b|local(x);x=send(x,b)
        steps+=1
    return x,b,steps,steps-seen[x,b]
def fillings(o):
    n=len(o[0]);choices={'-':[0],'+':[3],'0':[1,2]}
    for z in it.product(*(choices[a] for a in ''.join(o))):
        yield z[:n],z[n:]
def fixed(n):
    for z in it.product(range(4),repeat=2*n):
        x=z[:n],z[n:];r=local(x)
        if send(x,r)==x:yield x,r
if __name__=='__main__':
    for n in (3,4):
        by={}
        for x,r in fixed(n):by.setdefault(obs(x),[]).append((x,r))
        nfields=sum(map(len,by.values()))
        multi=diff=0
        for o,items in by.items():
            if len(items)>1:
                multi+=1
                if len({r for x,r in items})>1:
                    diff+=1;print(o,[(show(x),sorted(r)) for x,r in items])
        print('n fields projections multiple different_R',n,nfields,len(by),multi,diff)
        assert (nfields,len(by),multi,diff)=={3:(10,9,1,0),4:(18,15,1,1)}[n]
    for cap in (80,200):
        success=0;attempts=0;maxsteps=0
        for x,r in fixed(4):
            regs=set();cyc=set()
            for y in fillings(obs(x)):
                y2,b,steps,d=evolve(y,cap);attempts+=1;maxsteps=max(maxsteps,steps)
                regs.add(b);cyc.add((tuple(sorted(b)),d))
            ok=regs=={r};success+=ok
            print(obs(x),'R',sorted(r), 'ok',ok,'masks',len(regs),'cycles',len(cyc))
        print('cap, attempts, unfinished, max steps, equal, fail',cap,attempts,0,maxsteps,success,18-success)
        assert success==6
    with zipfile.ZipFile('inputs/XiReturn.zip') as z:
        rows=list(csv.DictReader(io.StringIO(z.read('XiReturn/runs/primary/fiber.csv').decode())))
    for n in [4,6,12]:
        a=[r for r in rows if int(r['n'])==n]
        print(n,'match',sum(int(r['final_equal_target']) for r in a),Counter(r['eventual_register'] for r in a),Counter(r['cycle_length'] for r in a))
