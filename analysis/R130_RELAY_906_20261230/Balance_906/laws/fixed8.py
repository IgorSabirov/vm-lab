"""The ensemble label is known. Exhaust all 147 two-stream weights summing to eight."""
from mixed import *
from collections import defaultdict
assert __debug__
v=defaultdict(list)
for fn in ('sectors.csv','fixed8.csv','zero8.csv'):
 for r in csv.DictReader(open(fn)):
    if r['N']=='8' and sum(map(int,r['load']))==8:v[r['load']].append(r)
assert set(v)=={''.join(map(str,w)) for w in product(range(9),repeat=4) if sum(w)==8 and w[0]+w[2] and w[1]+w[3]}
laws={x['code']for x in csv.DictReader(open('direct.csv'))}
assert len(laws)==9
status=Counter();counts=Counter();sel=[]
writer=csv.writer(sys.stdout,lineterminator='\n')
writer.writerow('load reason law past future loop x y'.split())
g='048C15D92EA6FB73'
for k,z in sorted(v.items()):
 assert len(z)==9 and {x['law']for x in z}==laws
 for r in z:
    if int(r['loop']):
        for s in (-1,1):check(r['law'],8,s,r['x'],r['y'],int(r['loop']),k)
 x=next(r for r in z if r['law']==g)
 ok=[r for r in z if r['past']!='0' and r['future']!='0']
 for r in ok:counts[r['law']]+=1
 if int(x['loop']):
    s='G_excluded';u=x
 elif any(r['law']!=g for r in ok):
    assert x in ok; s='alternative';u=next(r for r in ok if r['law']!=g)
 else:
    assert x in ok and all(int(r['loop']) for r in z if r['law']!=g)
    s='only_G';u=x;sel.append(k)
 status[s]+=1
 writer.writerow([k,s,*[u[j]for j in 'law past future loop x y'.split()]])
assert status=={'G_excluded':34,'alternative':112,'only_G':1} and sel==['2222']
print(status,counts,file=sys.stderr)
assert counts[g]==113
assert sum(int(z[0]['words'])for z in v.values())==10492560 # C(32,8)-2*C(16,8)
