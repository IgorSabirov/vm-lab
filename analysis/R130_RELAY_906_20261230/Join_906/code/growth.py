import sys,csv
from pathlib import Path
import induct,dense
from fractions import Fraction as Q
dest=Path(sys.argv[1])
def classify(c,r):
    return "period" if 'bounded_period'in r else "linear" if r.get('duration_slope')==0 else "root"
def growth():
 rows=[]
 for op in 'FYVXSG':
    induct.setlaw(op)
    if op=='G':
        for sign in [1,-1]:
            code=(dest/'fit.txt').read_text().strip()
            if sign==-1:code=''.join(format(code.index(j),'X')for j in '0123456789ABCDEF')
            assert ''.join(format(w[0],'X') for w in dense.L(dense.parse('0123456789ABCDEF'),sign))==code
    for word in ('3','33','2330','2303','23302330','906','906834'):
        for sign in [1,-1]:
            r=induct.find(word,sign)
            assert 'kappa' in r
            p=r['p']*(len(r['state'][2])-r['p'])
            kind=classify(op,r)
            g,h,d=r.get('delta_L'),r.get('passages_per_pair'),r.get('duration_slope')
            a,b,c,e=r.get('counts',[0]*4)
            rate=kind=='root' and r['kappa'] or (str(Q(g,r['duration0'])) if kind=='linear' else str(r['bounded_period']))
            if kind=='root':
                assert Q(rate)==Q(g,h)==Q(d,h*h)==Q(g*g,d)
                assert a+b-c-e==g
            rows.append([op,word,sign,p,kind,rate,g,h,d,a,b,c,e,r['anchor'],r.get('period_blocks'),r.get('duration0')])
 with open(dest/'growth.csv','w')as f:
    w=csv.writer(f,lineterminator='\n');w.writerow('op word sign P kind coefficient_or_period g h d split1 split2 merge1 merge2 anchor period_blocks duration0'.split());w.writerows(rows)
 assert len(rows)==84
 for word in ('2330','2303'):
    v={r[0]:Q(r[5])for r in rows if r[1]==word and r[2]==1 and r[4]=='root'}
    print(word,v,(v['G']-v['S'])-(v['V']-v['Y']))
growth()
