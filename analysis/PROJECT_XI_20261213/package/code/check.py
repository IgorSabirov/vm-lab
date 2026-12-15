"""Two independent finite representations. Geometric input first, label comparison last."""
import itertools as it
import sys, csv, json
from collections import Counter, defaultdict
from pathlib import Path
root=Path(__file__).resolve().parents[1]
src=root/'inputs'
out=Path(sys.argv[1])
out.mkdir(parents=True,exist_ok=False)
checks=[]
def check(tag,a,b=True):
    print(tag, a, 'OK' if a==b else 'FAILED', flush=True)
    if a!=b:raise AssertionError((tag,a,b))
    checks.append((tag,a,b,0,0,'OK'))
def read(name):
    with (src/name).open() as f:return list(csv.DictReader(f))
def write(name,head,data):
    with (out/(name+'.csv')).open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(head.split());w.writerows(data)
def cyc(g):
    left=set(g)
    cycles=[]
    while left:
        a=min(left);one=[]
        while a in left:
            one.append(a);left.remove(a);a=g[a]
        if a!=one[0]:raise AssertionError("not a permutation")
        cycles.append(one)
    return cycles
def lengths(g):return tuple(sorted(map(len,cyc(g))))
def fmt(xs):return '+'.join(map(str,xs))
def stringify(xs):return ''.join(map(str,xs))
def h(xs):return ''.join(format(i,'x') for i in xs)
def partitions(sets):return {x:frozenset(b) for b in sets for x in b}
data=json.loads((src/'partitions.json').read_text())
p,c=partitions(data['P']),partitions(data['C'])
ends=tuple(sorted(p))
nodeblocks=sorted(set(p.values()),key=min)
V=tuple(range(len(nodeblocks)))
node={x:nodeblocks.index(p[x]) for x in ends}
graph={node[x]:x for x in ends if len(c[x])==2}
rest={node[x]:x for x in ends if len(c[x])==4}
a={x:next(iter(p[x]-{x})) for x in ends}
m={v:node[next(iter(c[graph[v]]-{graph[v]}))] for v in V}
O={v:tuple(i for i in V if i!=v and i!=m[v]) for v in V}
# Count witnesses from matchings, with no previous wiring.
B=[b for b in it.permutations(ends) if all(b[i] in c[i] and b[i]!=i and b[b[i]]==i for i in ends)]
N={(i,j):sum(b[i]==a[j] for b in B) for i,j in it.product(ends,repeat=2)}
omega=Counter({(i,j):k-N[j,i] for (i,j),k in N.items() if k>N[j,i]})
check('matchings',len(B),3)
check('positive edges',len(omega),12)
check('positive total',sum(omega.values()),16)
check('arcs at G and D',all(omega[graph[v],rest[m[v]]]==2 and all(omega[rest[v],graph[w]]==1 for w in O[v]) for v in V))
# Every state above D is distinguished by destination, above G by origin.
slots=sorted((x,w) for x in ends for w in O[node[x]])
def routing(changes):
    Q={}
    for z in slots:
        x,w=z;v=node[x]
        if x==graph[v]:Q[z]=(rest[m[v]], m[w] if v in changes else w)
        else:Q[z]=(graph[w],v)
    return Q
def flip(g,v):
    res=g.copy()
    u,w=[(graph[v],a) for a in O[v]]
    res[u],res[w]=res[w],res[u]
    return res
def inventory(g,orbit):return Counter((z[0],g[z][0]) for z in orbit)
def whole(g):return any(inventory(g,orbit)==omega for orbit in cyc(g))
rules={frozenset(i for i,j in enumerate(mask) if j):None for mask in it.product((0,1),repeat=len(V))}
for b in rules:rules[b]=routing(b)
def bits(b):return stringify(int(i in b) for i in V)
check('16 distinct minimal lifts',len(set(tuple(g.items()) for g in rules.values())),16)
check('aggregate exact',sum(inventory(g,slots)==omega for g in rules.values()),16)
check('whole equivalent to one orbit',all(whole(g)==(lengths(g)==(16,)) for g in rules.values()))
check('flips equal symmetric differences',all(flip(g,v)==rules[b^{v}] for b,g in rules.items() for v in V))
full={b:g for b,g in rules.items() if whole(g)}
check('complete masks',sorted(map(bits,full)),['0001','0010','0100','1000'])
def score(g):return sum(whole(flip(g,v)) for v in V)
def covers(g):return all({x[0] for x in orb}==set(ends) for orb in cyc(g))
def score2(g):return sum(covers(flip(g,v)) for v in V)
freq=Counter(score(g) for g in rules.values())
check('distribution number of successes',sorted(freq.items()),[(0,9),(2,6),(4,1)])
check('unique all-site project',[bits(b) for b,g in rules.items() if score(g)==4],['0000'])
check('all-turn outcome',sorted(lengths(flip(rules[frozenset(V)],v)) for v in V),[(4,4,8)]*4)
check('pointwise majority zero',all(sum(v in b for b in full)==1 for v in V))
check('whole prior is not a realization',not whole(routing(set())))
write('variations','mask site old_cycles new_cycles whole projected_ends max_distinct_arcs',[
 (bits(b),v,fmt(lengths(g)),fmt(lengths(q)),int(whole(q)),int(covers(q)),max(len(inventory(q,orb)) for orb in cyc(q)))
 for b,g in rules.items() for v in V for q in [flip(g,v)]])
write('rules','mask k cycles whole success_sites alternative_aggregate alternative_projected_visits',[
 (bits(b), len(b),fmt(lengths(g)),int(whole(g)),score(g),sum(inventory(flip(g,v),slots)==omega for v in V),score2(g))
 for b,g in rules.items()])
# Relabellings act on entire collection of masks.
aut=[f for f in it.permutations(V) if all(f[m[i]]==m[f[i]] for i in V)]
def act(u,X):return frozenset(u[v] for v in X)
check('intrinsic group order',len(aut),8)
check('symmetric masks',sorted(bits(b) for b in rules if all(act(u,b)==b for u in aut)),['0000','1111'])
check('complete masks form one orbit',all({act(u,b) for u in aut}==set(full) for b in full))
check('no invariant complete choice',not any(all(act(u,b)==b for u in aut) for b in full))
# For every three distinct realizations predict the held-out one from the center and the single-switch premise.
loo=[]
for missing in full:
    seen=list(set(full)-{missing})
    center=frozenset(i for i in V if sum(i in s for s in seen)>=2)
    unseen={center^{i} for i in V}-set(seen)
    loo.append([bits(missing),bits(center),','.join(sorted(map(bits,unseen))),int(unseen=={missing})])
check('leave one out (algebraic check)',sum(i[-1] for i in loo),4)
write('leave_one_out','omitted majority predicted correct',loo)
def trace(g,z,n):
    r=[]
    for i in range(n):r.append(z[0]);z=g[z]
    return tuple(r)
def bag(g,n):return tuple(sorted(Counter(trace(g,z,n) for z in slots).items()))
dists=[len({bag(g,n) for g in rules.values()}) for n in range(1,5)]
check('distinct window bags all 16 rules',dists,[1,1,1,16])
# The local D-G-D-G test reads exactly one switch.
check('four-symbol test',all(((trace(g,z,4)[3]==graph[node[z[0]]])==(z[1] not in b)) for b,g in rules.items() for z in slots if z[0] in rest.values()))
for b,g in full.items():
    check('16 unchanged cyclic counts '+bits(b),all(inventory(g,c)==omega for c in cyc(g)))
rows=[];thresholds={}
for tag,domain in [('D',rest),('G',graph)]:
    for n in range(1,12):
        history=defaultdict(set)
        for b,g in full.items():
            for z in slots:
                if z[0] in domain.values():history[trace(g,z,n)].add(bits(b))
        w=max(map(len,history.values()))
        sample=min(k for k,d in history.items() if len(d)==w)
        rows.append([tag,n,len(history),w,stringify(sample),'/'.join(sorted(history[sample]))])
        if w==1 and tag not in thresholds:thresholds[tag]=n
check('worst-case symbol thresholds',thresholds,{'D':8,'G':9})
write('visibility','first symbols distinct_words max_compatible example compatible_masks',rows)
write('circuits','mask position end current_node marker next_end',[(bits(b),k,z[0],node[z[0]],z[1],g[z][0]) for b,g in full.items() for k,z in enumerate(cyc(g)[0])])
# Second route: use the original 16 numerical permutations without the reconstruction.
origS=read('slots.csv')
mapping={int(row['index']):(int(row['end']),node[int(row['marker'])]) for row in origS}
refs=read('minimal.csv')
check('prior all arc counts',omega==Counter({(int(r['x']),int(r['y'])):int(r['signed']) for r in read('witnesses.csv') if int(r['signed'])>0}))
check('old slots matched',set(mapping.values())==set(slots))
def signature(g):return tuple(g[z] for z in slots)
canonical={signature(g):b for b,g in rules.items()}
old=[]
for row in refs:
    f=[int(x,16) for x in row['images']]
    b=canonical[signature({mapping[i]:mapping[j] for i,j in enumerate(f)})]
    successes=0
    for x in graph.values():
        i,j=[i for i,z in mapping.items() if z[0]==x]
        q=f[:]
        q[i],q[j]=q[j],q[i]
        z=0;L=set()
        while z not in L:L.add(z);z=q[z]
        successes+=len(L)==16
    old.append([bits(b),row['images'],row['lengths'],fmt(lengths(rules[b])),successes,score(rules[b]),row['selected'],row['control']])
check('old masks distinct',len(set(row[0] for row in old)),16)
check('reference lengths and switch tests',all(x[2].replace('-','+')==x[3] and x[4]==x[5] for x in old))
check('selected T and control labels',all((x[0]=='0000')==bool(int(x[6])) and (x[0]=='1111')==bool(int(x[7])) for x in old))
write('comparison_old','mask old_images old_lengths new_lengths old_permutation_successes new_successes previous_T previous_T0',old)
# A transient change is not the same operation as a fixed re-wiring.
g=rules[frozenset()]
control=[]
for v in V:
    for z in slots:
        if z[0]==graph[v]:
            one=flip(g,v)[z]
            nxt=one
            visited={z}
            for _ in range(32):visited.add(nxt);nxt=g[nxt]
            control.append(len(visited))
check('initial changed step only incl start',sorted(set(control)),[9])
write('tests','name actual expected abs_error tolerance status',checks)
print('Total checks',len(checks))
