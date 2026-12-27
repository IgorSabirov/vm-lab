"""Cross-check the constraints against the named run and replay color statistics."""
from observations import *
from collections import defaultdict,Counter
def table(name):
    with (root/'inputs'/name).open()as f:return list(csv.DictReader(f))
def run():
    groups=defaultdict(list);prev=defaultdict(list);rows={}
    with gzip.open(O/'named.csv.gz','rt')as f:
        for r in csv.DictReader(f):
            if r['Bplus']=='1'and int(r['t'])>0:
                k=(r['Z'],r['t']);rows[k]=r
                groups[r['K'],r['C5'],r['C10']].append(k)
                if int(r['t'])<=7:prev[r['Kprev']].append(k)
    assert max(map(len,groups.values()))==2
    edges={tuple(sorted(g))for g in groups.values()if len(g)>1}
    tie={tuple(sorted((g[0],x)))for g in prev.values()for x in g[1:]}
    conditions=[set(),set()]
    for r in table('constraints.csv'):
        x,i,y,j,z=r.values();conditions[int(z)].add(tuple(sorted(((x,i),(y,j)))))
    assert conditions==[tie,edges] and (len(tie),len(edges))==(8581,334)
    for r in table('charged_pairs.csv'):
        for k in '12':
            e=rows[r['Z'+k],r['t'+k]]
            assert all(e[x]==r[x]for x in ('K','C5','C10'))and e['mask']==r['mask'+k] and e['Kprev']==r['Kprev'+k]
    print('Equality and conflict edges in named run match frozen constraints.')
    for L,label in [(34,'single'),(38,'double')]:
        assignment={v['Z']:int(v['class'])for v in table(label+'_starts.csv')}
        check={}
        for (z,j),r in rows.items():
            if j!='1':continue
            k=(r['Kprev'],r['C5'],r['C10'])if L==34 else r['Kprev']
            assert check.setdefault(k,assignment[z])==assignment[z]
        print('L',L,'launch keys',len(check))
if __name__=='__main__':run()
