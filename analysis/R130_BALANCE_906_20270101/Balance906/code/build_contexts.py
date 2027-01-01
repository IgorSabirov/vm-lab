"""Reproduce the greedy search that generated the finite certificate."""
from pathlib import Path
import sys,random,json
from joint_code import p,trace
V=[x for x in range(256) if p(x)==x]
def select(sign,t,n,seed):
    rng=random.Random(seed)
    classes=[V]
    chosen=[]
    for j in range(9000):
        c=[rng.choice(V) for _ in range(n-1)]
        for i in range(len(c)):
            if rng.randrange(3)==0:c[i]&=240
        if rng.randrange(2):c[rng.randrange(n-1)]|=3
        new=[]
        for group in classes:
            if len(group)==1:
                new.append(group)
                continue
            d={}
            for x in group:d.setdefault(trace(x,c,sign,t),[]).append(x)
            new.extend(d.values())
        if len(new)>len(classes):chosen.append([f'{x:02X}' for x in c])
        classes=new
        if len(classes)==144:return dict(steps=t,contexts=chosen)
    raise RuntimeError('No sufficient certificate found')
if __name__=='__main__':
    found={str(s):select(s,t,5,906) for s,t in [(1,4),(-1,3)]}
    assert found==json.loads(Path(__file__).with_name('contexts.json').read_text())
    print('Greedy search reproduced with seed 906.')
