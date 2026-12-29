"""Controls on all backgrounds passing the reflection test, after sym.py."""
from sym import BASE, M, L, C, J, csv, json, setcell, word, step, four, count_outside, transposition, mirror
from collections import Counter


def support(label):
    return frozenset((x*i, y*i, c if i==1 else J[c]) for i in (1,-1) for x,y,c in label)


def orbit(s):
    return {frozenset((a*u[k], b*u[1-k], u[2]) for u in s)
            for a in (1,-1) for b in (1,-1) for k in (0,1)}


def main():
    with (BASE/'maps.csv').open() as f:
        rows=list(csv.DictReader(f))
    out={}
    samples=[]
    for m in (1,2):
        tests=[r for r in rows if int(r['mode'])==m]
        assert len(tests)==2049
        chosen=[r for r in tests if transposition(r['map4']) and r['map4']!=r['map-4']]
        supports={support(json.loads(r['support'])) for r in chosen}
        assert len(supports)==len(chosen) and supports==orbit(next(iter(supports)))
        samples.append(supports)
        actions=Counter()
        for r in chosen:
            z=((0,)*L,)*2
            for dx,dy,c in support(json.loads(r['support'])):
                z=setcell(z,(M[0]+dx,M[1]+dy),c)
            for d in (1,-1):
                zs=four(z,M)
                for t in range(1,9):
                    zs=tuple(step(q,L,m,d) for q in zs)
                    if t==4:
                        f=word(zs,M)
                        assert f==r['map'+str(4*d)] and count_outside(zs,M)==4
                composed=''.join(f[int(c)] for c in f)
                actual=word(zs,M)
                assert actual!=composed
                actions[d,f,composed,actual]+=1
        out[str(m)]={'orbit_size':len(supports),
                     'uninterrupted':[dict(sign=d, map4=f, square=comp, map8=actual, count=n)
                        for (d,f,comp,actual),n in sorted(actions.items())],
                     'distinct_maps':{str(k):len({r['map'+str(k)] for r in tests}) for k in (1,2,3,4)}}
    out['shared_backgrounds']=len(set.intersection(*samples))
    print(json.dumps(out,indent=2))


if __name__=='__main__':
    main()
