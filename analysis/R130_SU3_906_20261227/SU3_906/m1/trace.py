"""Independent set implementation on the full 32 x 32 torus. Run without -O."""
from collections import Counter
from pathlib import Path
import json

assert __debug__
L = 32
R = (9,9)


def build(p,x,c):
    a,b = set(),set()
    for i in range(L):
        for j in range(L):
            if 9 <= i < 11 and 9 <= j < 13:
                k = i - 9 + 2*(j-9)
                v = (p>>k&1) + 2*(x>>k&1) if k else c
            elif 8 <= i <= 11 and 8 <= j <= 13:
                v = 0
            else:
                v = 1 + int((i+j)%4 >= 2)
            if v&1:
                a.add((i,j))
            if v&2:
                b.add((i,j))
    return a,b


def step(board, d):
    p,x=board[::d]
    counts = Counter(((i+a)%L, (j+b)%L) for i,j in x
                     for a,b in [(0,1),(0,-1),(1,0),(-1,0)])
    blocked = {((i+a)%L, (j+b)%L) for i,j in x
               for a in (-1,1) for b in (-1,1)}
    return (x,p ^ {q for q,n in counts.items() if n==1 and q not in blocked})[::d]


def color(z):
    return (R in z[0]) + 2*(R in z[1])


def main():
    data = json.loads(Path(__file__).with_name('clean.json').read_text())
    m1, = [r for r in data if (r['w'],r['h'],r['m'])==(2,4,1)]
    case = next(a for a in m1['full_checks'].values()
                if a['phases'][0]['word']=='0213' and a['phases'][0]['swap_layers'])
    a, T = case['phases'][0]['at'],case['time']
    p,x = case['p'],case['x']
    base = [build(p,x,c) for c in range(4)]
    z=base
    initial = next(r for r in case['preimages'] if r['input']==3)
    seed = build(initial['p'],initial['x'],0)[::(-1)**initial['lag']]
    assert not seed[0] & seed[1] and color(seed)==0
    for _ in range(initial['lag']):
        seed=step(seed,1)
    assert seed==base[3]
    print("lag", initial['lag'], "input=3, clean prehistory PASS")
    for t in range(2*T+a+1):
        if t%T in (0,a):
            words=''.join(str(color(s)) for s in z)
            ref=base if t%T==0 else sorted((s[::-1] for s in base),key=color)
            assert set(words)==set('0123')
            assert all(s==ref[color(s)] for s in z)
            print(t,'B' if t%T==0 else 'JB',words,'branch',words[3])
        next_z=[step(s,1) for s in z]
        assert [step(s,-1) for s in next_z]==z
        z=next_z


if __name__=='__main__':
    main()
