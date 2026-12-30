from atlas import *
def load(x):return list(csv.DictReader(open(x+'.csv')))
a=load('out/shift');b=load('out/independent')
for r in a:
 for t in b:
    if r['channels']==t['channel'] and r['h']==t['h']:
        assert t['classes']==r['classes']and t['unique']==r['full']
        assert int(t['not_returned_unique'])+int(r['not_returned_ambiguous'])==579594
for r in b:
    if r['h']=='77'and r['channel']in ('DYE','nonzero','positive','parity'):assert r['not_returned_unique']=='579594'
    if r['h']=='76'and r['channel']=='DYE':assert r['not_returned_unique']=='579590'
assert sum(int(r['count_no_shift']) for r in load('out/return'))==sum(729*math.comb(n-1,2)*math.comb(n,3)for n in range(3,7))==199017
assert all(int(r['period_or_0'])<=96 for r in load('out/return'))
for r in load('out/blind'):
 assert abs(int(r['t']))==1024 and int(r['N'])>6
assert len(load('out/blind'))==12
# Direct independent event code with labelled intersections, no ring updates.
n=0
for w in set(growing()+['4E0092','420492','710A48','502B48','941BA20','7286015','41BA209','6015728']):
 for s in (1,-1):
    obs=defaultdict(set)
    for block in clock.forecast(w,s,170):
        if min(row[0].t for row in block.values())>=160:break
        for (i,j),(ev,*_)in block.items():
            obs[ev.t].add((i,j,clock.color(ev.a),clock.color(ev.b)))
    else:raise AssertionError
    z=dense.parse(w)
    for i in range(160):
        y,u=dense.step(z,s)
        assert {(a,b)for a,b,*_ in marks(y,s)}=={v[:2]for v in obs[i]}
        assert any(a==2 and m&6==6 for m,a,b in y)==any(a==2 and x>=2 and c%2 for a,b,x,c in obs[i])
        z=u;n+=1
print(n,'exact signed steps')
