from pathlib import Path
import sys,csv
D=Path(sys.argv[1])
def table(n):
    with (D/(n+'.csv')).open() as f: return list(csv.DictReader(f))
with (D/'comparison.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['item','case','computed','control','delta','tolerance','pass'])
    def chk(item,tag,a,b,eps=0):
        diff=abs(a-b);w.writerow([item,tag,a,b,diff,eps,int(diff<=eps)]);assert diff<=eps
    for row in table('rank'):
        for t in map(str,range(7)):
            chk('exact_SVD',row['n']+'|'+row['masks_decimal']+'|'+t,int(row['exact_'+t]),int(row['svd_'+t]))
    for r,s in zip(table('unknown_exact'),table('unknown'),strict=True):
        for a,b in [('joint_exact','joint'),('same_exact','same_h'),('first_exact','first_diag_if_identified')]:
            chk(a,s['n']+'|'+s['w'],int(r[a]),int(s[b]))
    for r in table('memory'):
        chk('localize',r['n']+'|'+r['v']+'|'+r['layer'],int(r['identified_from_first_response']),int(r['v']))
print('Checks:',len(table('comparison')))
