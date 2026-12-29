import sys
sys.path.insert(0,'input')
from affine import *
from collections import Counter
for z in ('1333','2333'):
 p,x=start(z,1);seq=[];t=0;seen=defaultdict(list)
 for i in range(100000):
    n,ys,c=x
    key=(c,tuple(sorted(range(len(ys)),key=ys.__getitem__)),tuple((i,j,mod(u-v,n)) for i,u in enumerate(ys[:p]) for j,v in enumerate(ys[p:]) if mod(u-v,n)<2))
    seen[key].append(i)
    dt,xx,C=tick(x,p,1);seq.append((t,n,x,C));t+=dt;x=xx
 print(z,t,x,Counter(i-j for v in seen.values() for i,j in zip(v[1:],v) if i>60000).most_common(12),flush=True)
 c=[tuple(x[3]) for x in seq];v=c[-450:];ds=[i for i in range(1,60000) if c[-i-450:-i]==v];print(ds[:12],flush=True)
 for i in ds[:30]:
    j=99999-i
    try:ans=prove(seq[j][2],seq[-1][2],i,p,1)
    except AssertionError:continue
    print('proved',z,i,ans['kappa'],ans['passages_per_pair'],flush=True)
    for pre in range(1000,90000,2000):
        try:ans=prove(seq[pre][2],seq[pre+i][2],i,p,1)
        except AssertionError: continue
        print('early:',pre,i,flush=True);break
    break
