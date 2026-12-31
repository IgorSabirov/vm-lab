"""Comparing the four legal schedules with delayed onset."""
from echo import *
from collections import defaultdict
with (root/'build/control/recovery.csv').open() as f:V=list(csv.DictReader(f))
assert len(V)==19944
rr={(int(r['id']),int(r['s'])):r for r in V}
M=defaultdict(list)
with Path(sys.argv[3]).open() as f:
    for row in csv.DictReader(f):
        i,s=int(row['id']),int(row['s']);r=rr[i,s]
        if row['rank']=='1':assert row['plan']==r['position_plan']
        delta=tuple(ord(t)-52 for t in row['difference'])
        free=tuple(int(a)-int(b) for a,b in zip(r['d_live'],r['d_template']))
        assert delta[0]==free[-1] and delta[0]!=0
        M[r['post0'],s].append((free,delta,s))
assert len(M)==5016 and set(map(len,M.values()))=={4}
rows=[];wins=[];counts=[]
for s in [-1,1]:
    trials=[tuple(M[r['post0'],s]) for r in V if int(r['s'])==s]
    freq=Counter(trials);cs={k:circle(*k) for prog in freq for k in prog}
    print(s,len(freq),len(cs),flush=True)
    stats=Counter(tuple(int(cs[k][-1]) for k in keys) for keys in trials)
    for which,n in stats.items():counts.append([s,*which,n])
    print(stats)
    for n in [0,1,10,100,1000,10000,100000,-1]:
        if n>=0:
            grid=sorted((cmath.phase(cmath.exp(-1j*s*P*j)),j) for j in range(n+1))
            best={k:closest(grid,n,z[1],z[2],s) for k,z in cs.items()}
        else:best={k:(z[0],-1) for k,z in cs.items()}
        choices={p:min((*best[k],j) for j,k in enumerate(p,1)) for p in freq}
        values=[choices[p][0] for p in trials]
        row=[s,n,len(values),min(values),statistics.median(values),max(values),sum(v<.01 for v in values),sum(v<.001 for v in values),sum(v<1e-4 for v in values),sum(v<1e-5 for v in values),sum(v==0 for v in values),min((v for v in values if v>0.),default="")]
        rows.append(row);print(row,flush=True)
        if n in [100000,-1]:
            for p,m in freq.items():
                v,j,choice=choices[p];wins.append([s,trials.index(p)+1,m,n,j,choice,v])
for name,h,ls in [('all_plans','sign max_wait_72 rows min median max below1e-2 below1e-3 below1e-4 below1e-5 zero_inf min_positive',rows),('winners','sign first_id count max_wait_72 best_wait_72 rank best_residual',wins),('patterns','sign p1 p2 p3 p4 count',counts)]:
    with (out/(name+'.csv')).open('w') as st:
        z=csv.writer(st,lineterminator='\n');z.writerow(h.split());z.writerows(ls)
