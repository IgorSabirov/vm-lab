import csv,json,sys,math
from pathlib import Path
r=Path(sys.argv[1])
for f in ('certificate','odd','identity','mean','tensor'):
    assert json.load(open(r/(f+'.json')))==json.load(open('runs/'+f+'.json')),f
for f in ('two_time','suppression','window','powers','phase','late'):
    a=list(csv.reader(open(r/(f+'.csv')))); b=list(csv.reader(open('runs/'+f+'.csv')))
    assert len(a)==len(b) and a[0]==b[0]
    for k,(x,y) in enumerate(zip(a,b)):
        assert len(x)==len(y)
        for j,(u,v) in enumerate(zip(x,y)):
            if u==v:continue
            tol=1.e-6 if a[0][j]=='odd_div_t7' else 2.e-9
            assert math.isclose(float(u),float(v),abs_tol=tol,rel_tol=tol),(f,k,j,u,v)
print('Q7 validated')
