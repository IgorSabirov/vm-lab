from rank import *
from itertools import combinations
from collections import Counter
t={(r['seed'],int(r['ray'])):abs(float(r['shift_s']))for r in raw}
g=[1,-1]
def signatures(w):
    o=[]
    for s in g:
        z=dense.parse(w);logs=[]
        for _ in range(8):
            _,z=dense.step(z,s);logs.append((len(z),sig(z)))
        o.append(logs)
    return o
O={w:signatures(w)for w in B}
def key(w,channel,k,ss):
    if channel=='M':return m[w]
    if channel=='O':return tuple(tuple(O[w][g.index(s)][:k])for s in ss)
    if channel=='P':return tuple(P[w,s][:k]for s in ss)
    if channel=='D':return tuple(signals[w,s][0][:k] for s in ss)
    if channel=='L':return tuple(tuple(abs(x)for x in signals[w,s][0][:k])for s in ss)
    if channel=='E':return tuple(tuple(int((0,2)in ev)for ev in signals[w,s][1][:k])for s in ss)
    raise ValueError(channel)
def groups(c,k,ss):
    z=defaultdict(list)
    for w in B:z[tuple(key(w,j,k,ss)for j in c)].append(w)
    return sorted(' '.join(sorted(a))for a in z.values())
def stat(gs):
    words=[u.split()for u in gs]
    return len(words),sum(len(a)==1 for a in words),sum(len(a)*log2(len(a))/36 for a in words),sum(log2(len(a)/sum(pi[u]==pi[v]for v in a))/36 for a in words for u in a)
z=[]
for label,ss in [('+',[1]),('-' ,[-1]),('both',g)]:
    for k in range(1,9):
        for v in ('M','P','D','O','E','PM','PE','ME','PME','DME','OME','LME'):
            a=groups(v,k,ss);z.append([label,k,v,*stat(a),' / '.join(a)])
writer('partitions','sign k readout classes unique H_word H_pi members',z)
for k in (3,8):
    print(k,'P=D',groups('P',k,g)==groups('D',k,g),'P=O',groups('P',k,g)==groups('O',k,g))
    print(groups('PME',k,g))
    print('classical control',stat(groups('DME',k,g)),stat(groups('LME',k,g)))
def mindist(j,w,v,k,ss):
    if j=='M':return max(abs(t[w,s]-t[v,s])for s in ss)
    if j=='P':return max(abs(float(P[w,s][a])-float(P[v,s][a]))for s in ss for a in range(k))
    if j=='E':return sum(a!=b for x,y in zip(key(w,j,k,ss),key(v,j,k,ss))for a,b in zip(x,y))
data=[]
for j in 'MPE':
    others='MPE'.replace(j,'')
    crit=[]
    for w,v in combinations(B,2):
        if pi[w]==pi[v] or any(key(w,i,3,g)!=key(v,i,3,g)for i in others):continue
        d=mindist(j,w,v,3,g)
        assert d>0
        crit.append((d,w,v))
        data.append([j,others,w,v,pi[w],pi[v],d,mindist(j,w,v,3,[1]),mindist(j,w,v,3,[-1])])
    print('essential',j,len(crit),min(crit))
writer('required','missing retained w v pi_w pi_v gap gap_plus gap_minus',data)
print('tick and phase checks OK')
