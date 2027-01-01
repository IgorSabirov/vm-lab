import collections,csv,json,sys
from pathlib import Path
from itertools import product
D=Path(sys.argv[1]); root=Path(__file__).resolve().parents[1]
def read(name):
    with (D/name).open() as f:yield from csv.DictReader(f)
def save(name,header,rows):
    with (D/name).open('w') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(header.split());w.writerows(rows)
stats=collections.defaultdict(collections.Counter)
seen=set();nb=0
for r in read('verdict.csv'):
    if r['id']=='big':
        nb+=1
        assert r['verdict']=='finite'
        continue
    n=int(r['L0']);d=int(r['ray']);key=r['id'],d
    assert key not in seen;seen.add(key)
    for l in [0,n]:
        a=stats[l,d];a['words']+=1;a[r['verdict']]+=1
        if r['verdict']!='outside':a['paired']+=1
        if r['verdict']=='finite':
            f1,f2=int(r['first_H1']),int(r['first_H2'])
            a['seen_both']+=min(f1,f2)>=0
            a['both_at_0']+=int(r['both_H0'])
            a['SM_at_0']+=int(r['both_SM0'])
            a['both_at_once']+=int(r['both_anytime'])
            a['always_other']+=int(r['all_H2' if d==1 else 'all_H1'])
assert nb==2 and len(seen)==2*sum(16**n for n in range(1,5))
for n in range(1,5):
    for i in range(16**n):
        for d in (1,-1):assert (f'{i:0{n}x}',d) in seen
    for d in (1,-1):
        c=stats[n,d]
        assert c['paired']==(4**n-2*3**n+2**n)**2
        assert c['words']==16**n and c['paired']==sum(c[k] for k in ('finite','coexist_sorted','coexist_cycle','open'))
cols='words paired outside finite seen_both both_at_0 both_at_once SM_at_0 always_other coexist_sorted coexist_cycle open'
save('coverage.csv','n_0_is_total ray '+cols,([n,d]+[s[k] for k in cols.split()] for (n,d),s in sorted(stats.items())))
compar=[]
def add(c,key,unit,expect,got,attempt='main'):
    err=abs(got-expect)
    compar.append([c,attempt,key,unit,expect,got,err,err/abs(expect) if expect else 'NA',0,'PASS' if not err else 'FAIL'])
big={(int(r['ray']),int(r['t'])):r for r in read('large.csv')}
prior=json.load(open(root/'inputs/X_1024_256.json'))
for t,L in prior['points']:add('B',f'X_1024_256.json/{t}','vertices',L,int(big[1,t]['n']))
for d in (1,-1):
    add('A',str(d),'states',69904,stats[0,d]['words'])
    add('A',str(d),'both_capacities',12428,stats[0,d]['paired'])
    for k in ('finite','coexist_cycle','coexist_sorted','open'):
        add('A',str(d)+'/'+k,'same_count_on_other_ray',stats[0,-d][k],stats[0,d][k])
    f='H1' if d==1 else 'H2';f2='H2' if d==1 else 'H1'
    last=max(t for t in range(513) if int(big[d,t][f]))
    lastm=max(t for t in range(513) if int(big[d,t]['M1'])+int(big[d,t]['M2']))
    print('ray',d,'last',f,last,'last_M',lastm,'first_cert',next(t for t in range(513) if int(big[d,t]['cert'])),'first_sorted',next(t for t in range(513) if int(big[d,t]['all_inversions'])==0),'min_survivor',min(int(big[d,t][f2]) for t in range(513)))
    assert all(int(big[d,t]['K1_oriented'])==0 for t in range(last+1,513))
    assert all(int(big[d,t]['K2_oriented'])==0 for t in range(lastm+1,513))
    assert all(int(big[d,t][f2])>0 for t in range(513))
    rows=[r for r in read('local.csv') if int(r['ray'])==d]
    y=sum(int(r['at_two']) for r in rows)
    print('local',d,len(rows),y)
    for r in rows:
        for a,b in [('predicted','at_two'),('tag_b','seen_b'),('tag_a','seen_a')]:
            add('L',str(d)+'/'+r['site']+'/'+a,'tag_or_count',int(r[a]),int(r[b]),'local')
pulse=list(read('pulse.csv'))
with (D/'pulse96.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(pulse[0]),lineterminator='\n');w.writeheader()
    for r in pulse:
        d,m,t=int(r['ray']),int(r['omit_at']),int(r['t'])
        if t<=m+96:w.writerow(r)
        if r['branch']=='skipI' and t>m:continue
        orig=big[d,t-(r['branch']=='wait' and t>m)]
        for k in ['n','S1','S2','M1','M2','C1','C2']:assert r[k]==orig[k]
bounds=list(read('pulse_bounds.csv'))
save('bounds4.csv',' '.join(list(bounds[0])[:-2]),(list(r.values())[:-2] for r in bounds if r['mode']=='initial'))
for r in bounds:
    d,m=int(r['ray']),int(r['m'])
    add('P',f'{d}/{m}/return','steps',2,int(r['first_return']),r['mode'])
    add('P',f'{d}/{m}/predicted_by_sites','events',13 if d==1 else 10,int(r['first_count']),r['mode'])
    if r['mode']=='holdout':
        add('H',f'{d}/{m}/total','events',296 if d==1 else 431,int(r['acts_until_K1_zero']),'holdout')
        add('H',f'{d}/{m}/K_zero','steps',7*m+12 if d==1 else 5*m+148,int(r['first_K1_zero']),'holdout')
for r in read('family.csv'):
    d,m=int(r['ray']),int(r['m'])
    add('F',f'{d}/{m}/period_tested','ticks',m+1,int(r['period']),'named')
    add('F',f'{d}/{m}/return_count','events',2,int(r['acts_returned']),'named')
save('comparison.csv','claim_id attempt key unit expected observed abs_error rel_error tolerance status',compar)
print('comparisons',len(compar),'failed',[r for r in compar if r[-1]=='FAIL'])
