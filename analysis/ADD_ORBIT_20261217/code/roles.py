"""Post hoc nonblind audit of curvature, not used in the scores."""
from pathlib import Path
import sys,csv,itertools
from collections import defaultdict,Counter
root=Path(sys.argv[1]);base=Path(__file__).resolve().parents[1]
tot=Counter(); hist=Counter(); stats=Counter()
for fn in sorted((base/'design').glob('*.txt')):
    seeds={x.split()[0]:x.split()[1:3] for x in fn.read_text().splitlines()}
    with (root/'run'/fn.stem/'events.csv').open() as f:
        reader=csv.reader(f);next(reader)
        for idx,group in itertools.groupby(reader,lambda a:a[0]):
            law,w=seeds[idx]
            if law not in 'AD':continue
            P=sum(int(x)&1 for x in w)*sum(int(x)>>1 for x in w)
            g=defaultdict(list)
            for _,ray,t,i,j,d,k,p in group:
                if t=='0' and ray=='-1': continue
                sign=int(ray)*(1 if law=='A' else -1)
                g[i,j].append((int(t)*sign,int(d),'S' if int(k)*sign>0 else 'M'))
            for z in g.values():
                z.sort()
                for (t,a,p),(u,b,q) in zip(z,z[1:]):
                    stats[law,p+q,abs(b-a)]+=1
                for (t,a,p),(u,b,q),(v,c,r) in zip(z,z[1:],z[2:]):
                    if a!=b and b!=c:
                        delta=v-2*u+t
                        tot[law,p+q+r,P-delta]+=1
                        hist[idx,law,P,p+q+r,delta]+=1
with (root/'checks/roles.csv').open('w',newline='') as f:
    o=csv.writer(f);o.writerow(['case','law','P','kinds_A_order','delta_A_order','n'])
    o.writerows([*k,v] for k,v in sorted(hist.items()))
print(tot,stats)
assert sum(hist.values())==sum(int(a['number']) for a in csv.DictReader((root/'checks/second.csv').open()) if a['law'] in 'AD')
