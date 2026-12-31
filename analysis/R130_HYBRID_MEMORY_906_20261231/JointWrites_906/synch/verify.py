from collections import Counter
import csv

def data(p):
    with open(p) as f:return list(csv.DictReader(f))

check=Counter()
for r in data('hist.csv'):
    if int(r['ports'])==1:check[int(r['dir']),int(r['first_E'])]+=int(r['count'])
ref={(int(r['sign']),int(r['delay_from_write'])):int(r['n']) for r in data('single_control.csv')}
assert check==ref
print('Full single clock delay histogram agrees with the audit.')
for kind in ['sync','pair']:
    for d in ['1','-1']:
        rows=[r for r in data(kind+'.csv') if r['dir']==d]
        if kind=='sync':rows=[r for r in rows if r['ports']!='1']
        for label,group in [('all',rows)]+([] if kind=='sync' else [('same window',[r for r in rows if r['seam']=='0'])]):
            tot={key:sum(int(r[key]) for r in group) for key in ['n','both_changed','neither','I_only','E_only','unresolved','I_before_E','tie','E_before_I']}
            assert tot['n']==sum(tot[key] for key in ['both_changed','neither','I_only','E_only'])
            assert tot['E_before_I']==tot['E_only']==tot['unresolved']==0
            print(kind,d,label,tot)
r=data('classify.csv')
assert len(r)==9972
assert all(x['w1']!=x['w2'] and x['w1'][0]==x['w2'][0]=='A' and x['p1']==x['p2']!=x['reader'] and x['reader'][0]=='B' for x in r)
assert all(x['read_write']=='1' and x['nmeet1']==x['nmeet2']=='0' and x['read']==x['singleI1'] and x['singleI2']==x['singleE1']==x['singleE2'] for x in r)
assert all((x['added'] or x['removed'])=='S2/'+x['w1']+'/'+x['reader'] and abs(int(x['deltaSJ']))==1 for x in r)
print('Verified all tagged witness summaries.')
