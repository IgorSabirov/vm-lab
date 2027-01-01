"""Четыре граничных отношения. Автономная проверка, Python 3.9+.

Запуск: python3 ToV_Cycle.py
Параметр --deep дополнительно проверяет все локальные переименования
трёх вариантов для каждой из 1296 четвёрок перестановок.
Число шагов обхода не трактуется как физическое время.
"""
import argparse
from collections import Counter, defaultdict
from itertools import permutations, product
from math import factorial
import json


def walk(rules, start):
    path = [start]
    for f in rules:
        path.append(f[path[-1]])
    return tuple(path)


def around(rules):
    return tuple(walk(rules, x)[-1] for x in range(len(rules[0])))


def fixed(h):
    return tuple(i for i, j in enumerate(h) if i == j)


def inverse(p):
    return tuple(p.index(i) for i in range(len(p)))


def reverse(rules):
    return tuple(map(inverse, reversed(rules)))


def compose(a,b):
    return tuple(a[i] for i in b)


def enumerate_bijections(n, deep):
    P = tuple(permutations(range(n)))
    cases = tuple(product(range(n),repeat=4))
    hist,products = Counter(), Counter()
    marginals = [defaultdict(Counter) for _ in range(4)]
    from_one_solution = defaultdict(Counter)
    orbits = Counter()
    if deep:
        inv = {p:inverse(p) for p in P}
        law = {(a,b):compose(a,b) for a,b in product(P,repeat=2)}
        def mul(a,b):
            return law[a,b]
        relabel = {(a,b,c):mul(c,mul(b,inv[a])) for a,b,c in product(P,repeat=3)}
    labels_checked = 0
    for rules in product(P, repeat=4):
        h = around(rules)
        solutions = {walk(rules,i)[:-1] for i in fixed(h)}
        direct = {v for v in cases if all(rules[j][v[j]]==v[(j+1)%4] for j in range(4))}
        assert solutions==direct
        rev = reverse(rules)
        assert around(rev)==inverse(h)
        assert {walk(rev,i)[:-1] for i in fixed(around(rev))}=={(v[0],v[3],v[2],v[1]) for v in direct}
        k=len(direct)
        hist[k]+=1
        for item in direct:
            from_one_solution[item][k]+=1
        # Независимые переименования сводят первые три связи к тождественным.
        # Для последней связи остаётся класс сопряжённости полного обхода.
        canonical=min(compose(g,compose(h,inverse(g))) for g in P)
        orbits[canonical]+=1
        products[h]+=1
        for j in range(4):
            cut = rules[j+1:] + rules[:j]
            marginals[j][cut][k]+=1
            assert len({walk(cut,i) for i in range(n)})==n
            assert len(fixed(around(rules[j:]+rules[:j])))==k
        if deep:
            a,b,c,d=rules
            for u,v,w,z in product(P,repeat=4):
                hh=mul(relabel[z,d,u],mul(relabel[w,c,z],mul(relabel[v,b,w],relabel[u,a,v])))
                assert hh==mul(u,mul(h,inv[u]))
                labels_checked+=1
    assert len(products)==factorial(n)
    assert set(products.values())=={factorial(n)**3}
    by_h=Counter(len(fixed(p)) for p in P)
    assert all(len(group)==len(P)**3 and all(c==by_h for c in group.values()) for group in marginals)
    assert sum(hist.values())==len(P)**4
    seen={tuple(sorted(c.items())) for c in from_one_solution.values()}
    assert len(seen)==1 and len(from_one_solution)==n**4
    if n==3:
        assert dict(next(iter(seen)))=={1:8,3:8}
        assert len(orbits)==3
    return dict(total=sum(hist.values()), inequivalent_loops=len(orbits),
                completions_for_any_one_solution=dict(next(iter(seen))),
                by_number_of_solutions=dict(sorted(hist.items())),
                completions_for_any_three_maps=dict(sorted(by_h.items())),
                all_relabellings_verified=labels_checked)


def relations(n,regular):
    # Рёбра перехода представлены строками из 0 и 1. Пустые строки и
    # столбцы запрещены. В регулярном режиме степени всех вершин равны.
    out=[]
    for bits in product((0,1),repeat=n*n):
        rows=tuple(bits[j*n:(j+1)*n] for j in range(n))
        degrees=tuple(map(sum,rows))+tuple(map(sum,zip(*rows)))
        if min(degrees)>0 and (not regular or min(degrees)==max(degrees)):
            out.append(rows)
    return out


def enumerate_relations(n,regular):
    R=relations(n,regular)
    hist=Counter()
    unique=Counter()
    for a,b,c,d in product(R,repeat=4):
        k=sum(d[l][i] for i in range(n) for j in range(n) if a[i][j]
              for t in range(n) if b[j][t] for l in range(n) if c[t][l])
        hist[k]+=1
        if k==1:
            unique[tuple(sorted(sum(map(sum,x)) for x in (a,b,c,d)))]+=1
    return dict(rules=len(R),total=sum(hist.values()),by_number_of_solutions=dict(sorted(hist.items())),
                unique_by_edge_counts={str(kk):v for kk,v in unique.items()})


def run(deep):
    results={'two':enumerate_bijections(2,deep),'three':enumerate_bijections(3,deep),
             'two_relations':enumerate_relations(2,False),'three_regular_relations':enumerate_relations(3,True)}
    assert results['two']['by_number_of_solutions']=={0:8,2:8}
    assert results['three']['by_number_of_solutions']=={0:432,1:648,3:216}
    assert results['two_relations']['unique_by_edge_counts']=={'(2, 2, 2, 3)':64}
    assert results['three_regular_relations']['unique_by_edge_counts']=={'(3, 3, 3, 3)':648}
    r=(1,2,0)
    example=r,r,r,(0,2,1)
    results['example']=[walk(example,i) for i in range(3)]
    # Один и тот же согласованный след при двух разных законах.
    assert walk(example,0)==walk((r,r,r,(0,1,2)),0)
    assert around(example)!=around((r,r,r,(0,1,2)))
    return results

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--deep',action='store_true',help='полный контроль локальных переименований')
    print(json.dumps(run(parser.parse_args().deep),ensure_ascii=False,indent=2))
