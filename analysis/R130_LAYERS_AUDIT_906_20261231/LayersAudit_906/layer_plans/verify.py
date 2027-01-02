"""Replay each fastest optimal schedule independently using tagged ports."""
from pathlib import Path
import sys,csv,collections as C,json,re
R=Path(sys.argv[1])
sys.path.insert(0,str(R/'JointWrites_906/tests'))
from lineage import *
def lift(w):
    tags=C.Counter()
    def tag(v,a):
        if not v:return ZERO
        tags[a]+=1
        return (a+str(tags[a]),(0,1,4,5).index(v))
    return tuple((tag(c&5,'A'),tag(c>>1&5,'B')) for c in map(lambda t:int(t,16),w))
def orientation(z):
    w=word(z);i=w.find(canonical(w))
    if i<0:i=(w+w).find(canonical(w))
    assert i>=0
    return z[i:]+z[:i]
def E(z):
    events=I(z)[1]
    return sum(bool(a[1] and b[1]) for a,b in z)+sum((o=='J1')-(o=='S1') for o,_,_ in events)
def transition(z):
    v=I(z)[0]
    return Q(L(v,-1),-1)
def replay(x,y,plan,H):
    a=lift(x);b=lift(y)
    edits={};details=[]
    for q in plan.strip('/').split('/'):
        t,k=q.split('@')
        edits[int(t)]=[(int(h),s) for h,s in re.findall(r'(\d+)([AB])',k)]
    assert sum(map(len,edits.values()))==3
    for j in range(H+72):
        assert E(a)==E(b)
        if j>=H:assert canonical(word(a))==canonical(word(b))
        else:assert canonical(word(a))!=canonical(word(b))
        b=orientation(b);u=I(b)[0]
        if (word(b)[-1]+word(b)[0]) in ('12','84'):u=u[-1:]+u[:-1]
        z=L(u,-1)
        for k,name in edits.get(j,[]):
            bit=int(name=='B')
            label,c=u[k][bit];other=u[k][1-bit][0];assert label and other
            assert (c==3)!=(z[k][bit][1]==3)
            details.append([j,k,label,other,c,z[k][bit][1],FREE[c]])
            z=recolour(z,label,FREE[c])
        b=Q(z,-1);a=transition(a)
        if j+1==H:goal=canonical(word(a))
    assert canonical(word(a))==canonical(word(b))==goal
    return goal,details
g=list(csv.DictReader(open('graph.csv')))
stats={};records=[]
for multi in ('0','1'):
    sub=[r for r in g if r['multi']==multi]
    assert len(sub)==160
    d=C.Counter();times=C.Counter();common_t=C.Counter()
    for r in sub:
        first=[set(r[f'first{j}'].strip('/').split('/')) for j in range(2)]
        assert all(len(s)==8 for s in first) and not first[0]&first[1]
        common_t[len(set(q.split('@')[0] for q in first[0])&set(q.split('@')[0] for q in first[1]))]+=1
        for j in range(2):
            assert r[f'cost{j}']=='3'
            T=int(r[f't{j}']);times[T]+=1
            q=r[f'plan{j}'];assert q.split('/')[0] in first[j]
            goal,actions=replay(r[f'X{j}'],r['Y'],q,T)
            records.append([multi,r['Y'],r[f'X{j}'],T,goal,json.dumps(actions,separators=(',',':'))])
    stats[multi]=dict(words=len(sub),states=sum(int(r['nodes'])for r in sub),fastest=dict(times),shared_times=dict(common_t))
with open('plays.csv','w') as f:
    z=csv.writer(f);z.writerow('multi Y X ticks goal tagged'.split());z.writerows(records)
with open('stats.json','w') as f:json.dump(stats,f,indent=2,sort_keys=True)
print(stats)
