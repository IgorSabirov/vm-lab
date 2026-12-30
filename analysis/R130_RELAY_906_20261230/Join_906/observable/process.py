import sys,csv
from pathlib import Path
from collections import defaultdict,Counter
R=Path(sys.argv[1])
w={a['outputs_0_to_F']:a for a in csv.DictReader(open('wide.csv'))}
G='048C15D92EA6FB73'
d=defaultdict(lambda:defaultdict(dict))
for r in csv.DictReader((R/'windows.csv').open()):d[r['n']+r['weights']][r['law']][int(r['dir'])]=r
fields=('N','O','present','next','mask')
families={'all':[], 'sym':['symmetric'],'untrapped':['pass_plus','pass_minus','distinct'],'symmetric_untrapped':['symmetric','pass_plus','pass_minus','distinct']}
def typ(a):
    x=w[a];return '_'.join(x[k]for k in ('solo_A','solo_B','contact_A','contact_B'))
with (R/'optima.csv').open('w')as f:
    writer=csv.writer(f,lineterminator='\n')
    writer.writerow('sector subset laws goal both_resolved G+ G- best_minimax n_opt n_better a_winner winner+ winner- best_mean n_opt_mean G_mean n_better_mean a_mean_winner'.split())
    for sector,rows in d.items():
        assert len(rows)==144
        for label,tags in families.items():
            laws=[a for a in rows if all(w[a][tag]=='1' for tag in tags)]
            size=int(rows[G][1]['words'])
            def get(a,k):return [int(rows[a][s][k])for s in [1,-1]]
            for k in fields:
                m={a:max((t or 21)for t in get(a,k))for a in laws}
                best=min(m.values());opts=[a for a in laws if m[a]==best]
                av={a:max(get(a,'a'+k))for a in laws}
                minimum=min(av.values());winners=[a for a in laws if av[a]==minimum]
                guaranteed=all(m[a]<21 for a in winners)
                o=opts[0]
                writer.writerow([sector,label,len(laws),k,sum(x<=20 for x in m.values()),*get(G,k),
                           best if best<21 else '',len(opts) if best<21 else '',sum(x<m[G]for x in m.values()),o if best<21 else '',*get(o,k),
                           f'{1+minimum/size:.8f}'if guaranteed else '',len(winners)if guaranteed else '',
                           f'{1+av[G]/size:.8f}' if m[G]<21 else '',sum(av[a]<av[G]and m[a]<21 for a in laws),
                           winners[0] if guaranteed else ''])
assert set(d)==set(Path('settings.txt').read_text().split())
with (R/'aggregate.csv').open('w')as f:
    writer=csv.writer(f,lineterminator='\n')
    writer.writerow('load sizes goal eligible20 best_minimax G_max winners'.split())
    for weight in ('2222','1111','1122','2211','3333'):
        for sizes in (['34567','345678','348'] if weight=='2222' else ['34567']):
            for k in fields:
                q={a:max(int(d[n+weight][a][s][k]) or 21 for n in sizes for s in [1,-1])for a in w}
                b=min(q.values())
                writer.writerow([weight,sizes,k,sum(z<21 for z in q.values()),b if b<21 else '',q[G] if q[G]<21 else '',
                    ' '.join(sorted(a for a,t in q.items()if t==b and b<21))])
# Cross-check against frozen rows of the previous study for the same masks and targets
for r in csv.DictReader(open('previous.csv')):
    row=d[r['N']+r['layers']][G]
    for side,direction in [('plus',1),('minus',-1)]:
        for target,col in [('O','O'),('N','N'),('geometry','present'),('mask','mask')]:
            assert row[direction][col]==r[target+(side if target in ("O","N") else side.capitalize())]
print('Past comparison passed:',len(d),'sectors,',8*len(d),'windows')
