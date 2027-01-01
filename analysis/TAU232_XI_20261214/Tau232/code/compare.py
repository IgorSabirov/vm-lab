from pathlib import Path
import sys,csv
from math import comb
from collections import Counter
D=Path(sys.argv[1])
def read(name):
    with (D/(name+'.csv')).open() as f:return list(csv.DictReader(f))
def idx(name):return {int(t['n']):t for t in read(name)}
def run():
    checks=[]
    def check(id,k,a,b):
        a,b=int(a),int(b)
        checks.append([id,'primary',k,'integer',a,b,abs(a-b),'0' if a else 'NA: zero baseline','exact',0,'PASS' if a==b else 'FAIL'])
        assert a==b,(id,k,a,b)
    A,E,C=idx('limits26'),idx('exhaustive'),idx('cpp')
    for n in A:
        for key in A[n]:
            if key=='n':continue
            check('formula_cpp',str(n)+'/'+key,A[n][key],C[n][key])
            if n in E:check('formula_forward',str(n)+'/'+key,A[n][key],E[n][key])
        check('coverage',n,comb(n,n//2),C[n]['starts_balanced'])
    for n,row in E.items():
        check('words',n,2**n,row['tested'])
        if n%2:check('odd',n,0,row['A'])
    for row in read('old10'):
        check('old_direct',row['w'],row['tau_old'],row['tau_forward'])
        check('old_bonds',row['w'],row['tau_old'],row['tau_bonds'])
    bypair=read('pairs10')
    for t,k in enumerate([12,24,16,8]):
        check('pairs10_time',t,k,sum(x['stabilization']==str(t) for x in bypair))
    for s in (2,4,6,8):
        check('shift',s,15,sum(x['left_shift_to_Jw']==str(s) for x in bypair))
    assert len(bypair)==60 and all(x['merge_t']=='-1' for x in bypair)
    last=Counter(tuple(sorted((x['limit'],x['Jlimit']))) for x in bypair)
    assert Counter(last.values())==Counter({11:4,2:8})
    classes=[]
    for key in sorted({r['orbit'] for r in read('n10_n12') if r['n']=='10'}):
        w=[r for r in read('n10_n12') if r['orbit']==key]
        two=[r['w'] for r in w if r['self']=='1'];assert len(two)==2
        classes.append([key,len(w),*two,(len(w)-2)//2,w[0]['preperiod'],w[0]['period'],w[0]['eventual_orbit']])
    with (D/'classes10.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow('orbit size self1 self2 Jpairs preperiod period eventual_orbit'.split());w.writerows(classes)
    with (D/'comparison.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow('claim attempt key units reference independent absolute_error relative_error uncertainty tolerance status'.split());w.writerows(checks)
    print(len(checks),'checks, all equal. Balanced C++ starts:',sum(int(r['starts_balanced']) for r in C.values()))
run()
