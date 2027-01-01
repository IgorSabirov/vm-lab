"""Exhaustive, deterministic tests on the four-node xi block. No F assigned by pairing."""
from itertools import product, permutations
from pathlib import Path
from collections import Counter
from math import lcm
import json,csv,sys
root=Path(__file__).resolve().parents[1]
od=Path(sys.argv[1])
od.mkdir(parents=True,exist_ok=True)
def save(name,header,rows):
    with (od/(name+'.csv')).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(header.split());w.writerows(rows)
def read(p):
    with p.open() as f:return list(csv.reader(f))
def fmt(row):return ''.join(map(str,row))
def neg(h):return tuple(-v for v in h)
def pm(h):return ''.join('+' if x==1 else '-' for x in h)
v=range(4)
rules=[fmt(b) for b in product([0,1],repeat=4)]
units=[b for b in rules if b.count('1')==1]
X=[(s,i,w) for s in (0,1) for i in v for w in ((i-1)%4,(i+1)%4)]
def op(x,b):
    s,i,w=x
    return (0,w,i) if s else (1,i^2,w^(2*int(b[i])))
pred={b:tuple([op(x,b) for x in X].index(y) for y in X) for b in rules}
def step(h,b):return tuple(h[i] for i in pred[b])
def orbit(b):
    left=set(range(16));length=[]
    while left:
        i=min(left);n=0
        while i in left:left.remove(i);n+=1;i=pred[b][i]
        length.append(n)
    return sorted(length,reverse=True)
period={b:lcm(*orbit(b)) for b in rules}
def out(h):return tuple(a+b for a,b in zip(h[::2],h[1::2]))
def bd(z):return tuple(-z[i]-z[4+i] for i in v)+(z[0]+z[2],z[1]+z[3],sum(z[4:]))
def closed(z):return any(z) and not any(bd(z))
def vecit(h,b,n):
    for j in range(n):h=step(h,b)
    return h
hidden=[tuple(w for x in s for w in (x,-x)) for s in product([1,-1],repeat=8)]
stationary={b:h for b in rules for h in hidden if h[0]>0 and step(h,b)==h}
assert sum(step(h,b)==h for h in hidden for b in rules)==4
assert list(stationary)==['0000','1111']
assert list(read(root/'inputs/base/modes.csv'))[1:]==[[('G','D')[x[0]],str(x[1]),str(x[2]),str(stationary['0000'][i]),str(stationary['1111'][i])] for i,x in enumerate(X)]
arcs=[];f0=[];traces=[]
for b in rules:
    for r,h in stationary.items():
        z=[]
        for t in range(period[b]):
            y=out(h);z.append(y)
            traces.append([b,r,t,*y,*bd(y),int(closed(y))])
            h=step(h,b)
        ok=any(closed(z[t-1]) and closed(z[t]) for t in range(len(z)))
        if ok:arcs.append((r,b))
        f0.append([r,b,int(ok)])
assert [[str(z) for z in row] for row in traces]==read(root/'inputs/base/flow.csv')[1:]
save('P0','reference rule response reverse_defined reverse_response',[r+[int(r[1] in stationary),int((r[1],r[0]) in arcs) if r[1] in stationary else 'NA'] for r in f0])
print('P0',arcs, 'reverse defined',sum(b in stationary for r,b in arcs))
stats={'P0':arcs}
# P1. Enumerate by the image of representatives, using only well-definedness on each orbit.
G=[g for g in permutations(v) if all(g[i^2]==(g[i]^2) for i in v)]
def tr(g,b):return ''.join(b[g.index(i)] for i in v)
def equiv(domain):
    reps=[];choices=[];left=set(domain)
    while left:
        x=min(left);reps.append(x);left-={tr(g,x) for g in G}
        opt=[]
        for y in domain:
            imgs={(tr(g,x),tr(g,y)) for g in G}
            if len(imgs)==len({u for u,w in imgs}):opt.append(dict(imgs))
        choices.append(opt)
    rows=[]
    for seq in product(*choices):
        f={k:v for comp in seq for k,v in comp.items()}
        bij=len(set(f.values()))==len(domain)
        inv=all(f[f[k]]==k for k in domain)
        free=all(f[k]!=k for k in domain)
        rows.append([int(bij),int(inv),int(free),*[f[k] for k in domain]])
    print('P1',len(domain),'D4 order',len(G),reps,[len(c) for c in choices],Counter(tuple(r[:3]) for r in rows))
    save('P1_'+str(len(domain)),'bijective involution fixed_point_free '+' '.join(domain),rows)
    return dict(total=len(rows),bijections=sum(r[0] for r in rows),involutions=sum(r[1] for r in rows),free_involutions=sum(r[1]*r[2] for r in rows))
for D in (units,rules):stats['P1_'+str(len(D))]=equiv(D)
# P2. Observable preservation after a directed switch, without fixing the second rule.
def length(h,b,relax):
    z=out(h)
    for j in range(period[b]):
        h=step(h,b);a=out(h)
        if (not closed(a)) if relax else (a!=z):return str(j)
    return 'inf'
score=lambda x:999 if x=='inf' else int(x)
rows=[];win=[]
for x in units:
    h=stationary['0000'];t=0
    while True:
        z=out(h);h=step(h,x);t+=1
        if closed(z) and z==out(h):break
        assert t<=period[x]
    for shift in (-1,0,1):
        start=vecit(stationary['0000'],x,t+shift)
        for relaxed in (0,1):
            d={y:length(start,y,relaxed) for y in rules}
            for y,val in d.items():rows.append([x,t+shift,shift,relaxed,y,val])
            for domain in (units,rules):
                m=max(score(d[y]) for y in domain)
                best=[y for y in domain if score(d[y])==m]
                win.append([x,t+shift,shift,relaxed,len(domain),d[best[0]],len(best),' '.join(best)])
            if x=='1000':print('P2',t+shift,relaxed,[(y,d[y]) for y in units],win[-1][5:])
save('P2','first switch shift relaxed second length',rows)
save('P2w','first switch shift relaxed domain max_count tie_count winners',win)
stats['P2']=[w for w in win if w[2:5]==[0,0,4]]
# P3 and P4. First return to the named set, including immediate and same-direction returns.
def returning(h,b,S):
    x=h
    for t in range(1,period[b]+1):
        x=step(x,b)
        if x in S:return t,x
    raise RuntimeError
H={h:(r,1) for r,h in stationary.items()}
H.update({neg(h):(r,-1) for r,h in stationary.items()})
rows=[];rec=[]
for b in rules:
    for h in stationary.values():
        t,x=returning(h,b,H);s,y=returning(x,b,H)
        rows.append([b,H[h][0],t,*H[x],s,*H[y],int(y==h),int(y in (h,neg(h))),int(any(any(out(vecit(h,b,k))) for k in range(period[b])))])
    if rows[-1][1]!=rows[-1][3] or rows[-2][1]!=rows[-2][3]:print('P3',rows[-2:])
save('P3','rule start t1 line1 sign1 t2 line2 sign2 signed_return projective_return ever_visible',rows)
stats['P3']=[r for r in rows if r[1]!=r[3]]
summ=[]
for b in rules:
    table={h:returning(h,b,sethid) for sethid in [set(hidden)] for h in hidden}
    assert len(set(x for t,x in table.values()))==len(hidden)
    lengths=Counter()
    for h,(t,x) in table.items():
        s,y=table[x]
        z=h
        for j in range(1,257):
            z=table[z][1]
            if z in (h,neg(h)):break
        lengths[j]+=1
        rec.append([b,pm(h),t,pm(x),s,pm(y),int(y==h),int(y in (h,neg(h))),j])
    chunk=rec[-256:]
    summ.append([b,sum(r[6] for r in chunk),sum(r[7] for r in chunk),dict(sorted(lengths.items()))])
print('P4',summ)
save('P4','rule start t1 image t2 second signed_return projective_return projective_period',rec)
save('P4sum','rule signed_count projective_count period_counts',summ)
stats['P4']={'cases':len(rec),'signed':sum(r[6] for r in rec),'projective':sum(r[7] for r in rec)}
# P5. Exact finite identifiability witness (arbitrary finite maps).
cases=[]
for n in (3,4,5,6):
    sets=[(1,)+f for f in product(range(n),repeat=n-1)]
    for bij in (0,1):
        a=[f for f in sets if not bij or len(set(f))==n]
        cases.append([n,bij,len(a),sum(f[1]==0 for f in a),sum(all(f[f[i]]==i for i in range(n)) for f in a)])
save('P5','n require_bijection maps return_at_first global_involutions',cases)
print('P5',cases)
print(stats['P4'])
(od/'summary.json').write_text(json.dumps(stats,indent=2)+'\n')
