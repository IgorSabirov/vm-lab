"""Search all four-input response maps with the SAME returned exterior.
This file is standalone. Python 3.10+, without -O, no third-party packages.
"""
from itertools import permutations
from collections import Counter
from math import gcd
from pathlib import Path
import json

assert __debug__


def cycles(w, h, m):
    """Exact second-order rule restricted to a guarded rectangle."""
    n = w * h
    q = 1 << n
    masks = []
    for i in range(n):
        orth = diag = 0
        for j in range(n):
            dx, dy = abs(i % w - j % w), abs(i // w - j // w)
            if dx + dy == 1:
                orth |= 1 << j
            if dx == dy == 1:
                diag |= 1 << j
        masks.append((orth, diag))
    f = [sum(1 << i for i, (a, b) in enumerate(masks)
             if 1 <= (x & a).bit_count() <= m and x & b == 0) for x in range(q)]
    N = q * q
    oid, offset, periods = [-1]*N, [0]*N, []
    for a in range(N):
        if oid[a] >= 0:
            continue
        z, t = a, 0
        while oid[z] == -1:
            oid[z], offset[z] = len(periods), t
            z = (z >> n) | (((z & (q-1)) ^ f[z >> n]) << n)
            t += 1
        assert z == a
        periods.append(t)
    return oid, offset, periods


def first_return(states, perm, oid, off, periods):
    # The exterior used in full() alternates with period two.
    res, step = 0, 2
    for u, j in zip(states, perm):
        v = states[j]
        if oid[u] != oid[v]:
            return None
        mod = periods[oid[u]]
        diff = off[v] - off[u] - res
        g = gcd(step, mod)
        if diff % g:
            return None
        k = (diff // g * pow(step // g, -1, mod // g)) % (mod // g)
        res += k * step
        step *= mod // g
    return res or step


def sweep(w, h, m):
    oid, off, periods = cycles(w, h, m)
    n = w*h
    q = 1 << n
    count, clean, best = Counter(), Counter(), {}
    all_maps = [(0, *img) for img in permutations((1, 2, 3))]
    # All permutations are considered. No specific exchange is inserted.
    for j in range(n):
        bit = 1 << j
        for bg in range(q*q):
            if bg & (bit | (q*bit)):
                continue
            p, x = bg % q, bg // q
            states = (bg, bg | bit, bg | (q*bit), bg | bit | (q*bit))
            for perm in all_maps:
                t = first_return(states, perm, oid, off, periods)
                if t is None:
                    continue
                word = ''.join(map(str, perm))
                count[word] += 1
                key = (t, (p | x).bit_count(), j, p, x)
                if p & x == 0:
                    clean[word] += 1
                    best[word] = min(key, best.get(word, key))
    return dict(w=w,h=h,m=m,fibers=n*4**(n-1),no_overlap=n*3**(n-1),
                count=count,disjoint=clean,best=best)


def full(entry, w, h, m, L=32):
    """Independently replay both signs on the complete torus, with no masks frozen."""
    t, _, j, p, x = entry
    cx, cy = 9+j%w, 9+j//w
    def f(x):
        return [[int(all(not x[(y+a)%L][(z+b)%L] for a in (-1,1) for b in (-1,1))
                 and 1 <= x[(y-1)%L][z]+x[(y+1)%L][z]+x[y][(z-1)%L]+x[y][(z+1)%L] <= m)
                 for z in range(L)] for y in range(L)]
    def step(state,d):
        a, b = state[::d]
        c = f(b)
        return (b, [[u ^ v for u, v in zip(s,r)] for s,r in zip(a,c)])[::d]
    def make(y,z):
        a,b = z - 9, y - 9
        if 0 <= a < w and 0 <= b < h:
            k = b*w+a
            return (p >> k & 1)+2*(x >> k & 1)
        if -1 <= a <= w and -1 <= b <= h:
            return 0
        return 1 + int((y+z)%4 >= 2)
    bg = [[make(y,z) for z in range(L)] for y in range(L)]
    assert bg[cy][cx] == 0 and max(map(max,bg)) < 3
    def initial(c):
        bg[cy][cx] = c
        return tuple([[v >> k & 1 for v in row] for row in bg] for k in range(2))
    starts = [initial(c) for c in range(4)]
    def modelfield(state):
        return state[0][cy][cx] + 2*state[1][cy][cx]
    # Find every common output background for four inputs, allowing the
    # background to change between phases. No particular phase is selected.
    responses = []
    history = starts[:]
    for tick in range(1,t+1):
        history = [step(s,1) for s in history]
        def clear(si):
            return tuple(tuple(tuple(z if (x,y)!=(cx,cy) else 0 for x,z in enumerate(row))
                               for y,row in enumerate(layer)) for layer in si)
        if len({clear(s) for s in history}) == 1:
            responses.append(dict(at=tick, word=''.join(str(modelfield(s)) for s in history),
                                  swap_layers=clear(history[0])==clear(starts[0][::-1]),
                                  background_returned=clear(history[0])==clear(starts[0]),
                                  state=history))
    for hit in responses:
        block = hit.pop('state')
        aligned = sorted(block,key=lambda state:modelfield(state))
        word = ''
        for state in aligned:
            for _ in range(t):
                state=step(state,1)
            assert state in aligned
            word += str(aligned.index(state))
        hit['next_return'] = word
    preimages = []
    history = starts[:]
    for lag in range(1,t+1):
        history = [step(s,-1) for s in history]
        for i,state in enumerate(history):
            if any(u['input']==i for u in preimages):
                continue
            if modelfield(state) == 0 and all(not (a and b) for r,s in zip(*state)
                                                for a,b in zip(r,s)):
                def bits(layer):
                    return sum(layer[9+i//w][9+i%w]<<i for i in range(w*h))
                a,b = map(bits,state)
                z=state
                for _ in range(lag):
                    z=step(z,1)
                assert z==starts[i]
                preimages.append(dict(input=i,lag=lag,p=a,x=b))
    runs = []
    for d in (1,-1):
        paths = []
        for c, state in enumerate(starts):
            path = str(c)
            for k in range(1, t+1):
                nxt = step(state,d)
                assert step(nxt,-d) == state
                state = nxt
                path += str(state[0][cy][cx] + 2*state[1][cy][cx])
            target = starts[int(path[-1])]
            assert target == state
            paths.append(path)
        runs.append(dict(direction=d,paths=paths,word=''.join(s[-1] for s in paths)))
    return dict(time=t,j=j,p=p,x=x,center=[cx,cy],runs=runs,phases=responses,preimages=preimages)


def main():
    results = []
    for w,h,m in [(2,2,1),(2,3,1),(2,4,1),(2,4,2)]:
        data = sweep(w,h,m)
        print(data,flush=True)
        checks = {}
        for word, entry in sorted(data['best'].items()):
            if word != '0123' and word not in checks:
                a = full(entry,w,h,m)
                assert a['runs'][0]['word'] == word
                b = full((*entry[:3],entry[4],entry[3]),w,h,m)
                J = [0,2,1,3]
                assert b['runs'][1]['word'] == ''.join(str(J[int(word[J[i]])]) for i in range(4))
                checks[word] = a
                checks[b['runs'][0]['word']] = b
        data['full_checks'] = checks
        results.append(data)
    path = Path(__file__).with_name('clean.json')
    path.write_text(json.dumps(results, ensure_ascii=False, indent=2, sort_keys=True)+'\n')


if __name__ == '__main__':
    main()
