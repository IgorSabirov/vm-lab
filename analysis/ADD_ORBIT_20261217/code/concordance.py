import csv,sys
from pathlib import Path
from collections import Counter
q=Path(sys.argv[1])
def rows(name):return list(csv.DictReader((q/name).open()))
def total(r,k):return sum(int(x[k]) for x in r)
with (q/'comparison.csv').open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow('claim_id,attempt,source,unit,expected,observed,absolute_error,relative_error,uncertainty,tolerance,status'.split(','))
    def check(c,src,metric,a,b):
        w.writerow([c,'final',src,metric,a,b,abs(a-b),abs(a-b)/abs(a) if a else 'undefined at zero','exact integer',0,'OK' if a==b else 'FAIL'])
        assert a==b,(c,a,b)
    ra=[a for f1 in sorted((q/'run').glob('*/rays.csv')) for a in rows(f1)]
    check('C1','run/*/rays.csv','restored',len(ra),total(ra,'restored'))
    nr=rows('checks/native_comparison.csv')
    check('C1','checks/native_comparison.csv','three_copies',3*total(nr,'base_events'),total(nr,'three_cover_events'))
    check('C1','checks/native_comparison.csv','errors',0,total(nr,'errors'))
    results=rows('checks/paired.csv')
    for law,sign in [('A','plus'),('D','minus')]:
        v=[x for x in results if x['block']=='enum' and x['law']==law]
        mixed=sum(4**i-2*2**i+1 for i in range(1,7))
        for col in ('switch','tail'):
            check('C2','checks/paired.csv:enum/'+law,col+'_'+sign,mixed,sum(a[col]==sign for a in v))
    s=rows('checks/roles.csv')
    for k in ('SSS','MSS'):
        e=[a for a in s if a['kinds_A_order']==k]
        check('C3','checks/roles.csv:'+k,'correct_delta',total(e,'n'),sum(int(a['n']) for a in e if int(a['delta_A_order'])==int(a['P'])-(k=='MSS')))
    check('C3','checks/second.csv vs roles.csv','triples_AD',total([i for i in rows('checks/second.csv') if i['law'] in 'AD'],'number'),total(s,'n'))
    check('C3','checks/gap.csv','errors_visible',0,sum(a['status']=='bad' for a in rows('checks/gap.csv')))
    for a in rows('long/results.csv'):
        for metric in ('bad_delta','bad_w'):
            check('C4','long/results.csv:'+a['id'],metric,0,int(a[metric]))
        check('C4','long/results.csv:'+a['id'],'complete_pairs',int(a['na'])*int(a['nb']),int(a['P']))
    check('C5','checks/reversal.csv','mismatches',0,total(rows('checks/reversal.csv'),'mismatches'))
    rays=rows('extra/rays.csv')
    check('C5','extra/rays.csv','restored',len(rays),total(rays,'restored'))
    for a,b in [('positive','negative')]:
        z=rows('extra/traces.csv');check('C5','extra/traces.csv','positive_negative',total(z,a),total(z,b))
    z=rows('extra/witness.csv')
    check('C5','extra/witness.csv','x62_opposite_signs',2,len(set(int(i['D2']) for i in z if int(i['D2']))))
print('Integer comparisons passed')
