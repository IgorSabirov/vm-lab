"""Count targets, not identities, for each row of the reachable pre-I table."""
from common import *
@memo(None)
def mask(s):return O(decode(s))
def attributes(r):
    i,x,y,b,path=r
    u=norm(step(y)[0])
    p=tuple(mask(t.split(':')[1]) for t in path)
    assert p[-1]==O(x)==O(y)
    assert len(p)-1<=72 and tuple(reversed(p[:-1]))==om[x][:len(p)-1]
    obs=p+(O(u),)
    return obs,u
trajectories={r[0]:attributes(r) for r in items}
nat=C.defaultdict(list)
for x in clean:nat[O(x)].append(x)
def candidates(x,p):
    return [t for t in nat[O(x)] if om[t][:len(p)-2]==p[:-2][::-1]]
modes='O C Y parents_Y Y_E72 Y_d1 Y_d3 Y_d4 Y_d10 Y_d11 Y_d20 d72 E72 Ed72 O_d20 prefix prefix_word'.split()
def counts(budget):
    layer={k:C.defaultdict(set) for k in modes}
    keys={}
    for i,x,y,b,path in items:
        if b>budget:continue
        obs,u=trajectories[i]
        m=O(y);h=d[x]
        Cval=sum(bool(t&a) and bool(v&a) for t,v in zip(y,y[1:]+y[:1]) for a in (5,10))
        z=(m,Cval,y,y,(y,E[x]),*((y,h[:l]) for l in (1,3,4,10,11,20)),h,E[x],(E[x],h),(m,h[:20]),obs,(obs,u))
        assert len(z)==len(modes)
        for k,key in zip(modes,z):
            layer[k][key].add(x if k!='parents_Y' else clean[x])
        keys[i]=z
    vals={i:[len(layer[k][key]) for k,key in zip(modes,z)] for i,z in keys.items()}
    for j,k in enumerate(modes):
        sizes=list(map(len,layer[k].values()))
        form.append([budget,k,len(keys),len(sizes),sum(n>1 for n in sizes),max(sizes),sum(a[j]>1 for a in vals.values())])
    if budget==10:
        rows=[];tri=[];counter=C.Counter()
        for i,x,y,b,path in items:
            p,u=trajectories[i];qs=candidates(x,p)
            assert x in qs and all(O(nxt[t])!=p[-1] for t in qs)
            row=vals[i]
            key=(len(qs)>1,row[-2]>1,row[-1]>1)
            counter[key]+=1
            g=layer['Y'][y]
            n=1+int(y in clean and y not in g)
            assert row[2]==row[4] and row[-1]==1 and row[9]==1
            xs=list(g)
            def lag(xs):return max((depth(d[t],d[v]) for t,v in pairs(xs)),default=0)
            rows.append([i,b,encode(x),encode(y),encode(u),len(p)-2,len(qs),len(g)+n-1,lag(xs),lag(xs+([y] if n==2 else [])),*row])
            if i in (13460,13511,3068,3099,2882,3585,3549,16225,16204):
                tri.append(dict(row=i,x=encode(x),y=encode(y),mask=encode(O(y)),C_y=sum(bool(t&a) and bool(v&a) for t,v in zip(y,y[1:]+y[:1]) for a in (5,10)),parents=clean[x],other_goals=sorted(encode(t) for t in g if t!=x),past_d=signed(d[x][:20]),clean_cmd=display(step(x)[2]),live_cmd=display(step(y)[2]),counts=dict(zip(modes,row))))
        write('journal.csv','row minimum X Y after_Y observed_steps clean_filter alternatives_safe lag_bad lag_safe '+' '.join('n_'+name for name in modes),rows)
        (out/'witness.json').write_text(json.dumps(tri,indent=2)+'\n')
        print(counter)
        write('prefix.csv','several_clean several_observed several_with_live rows',[[int(a),int(b),int(c),n] for (a,b,c),n in sorted(counter.items())])
form=[]
for b in (2,3,10):counts(b)
write('marginals.csv','budget feature rows classes several_goals max_goals rows_several_goals',form)
