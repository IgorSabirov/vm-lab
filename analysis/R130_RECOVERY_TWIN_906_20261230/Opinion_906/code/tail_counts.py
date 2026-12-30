from wait import *
from fractions import Fraction
A=list(csv.DictReader(open('results/full_affine.csv')))
assert len(A)==192 and all(r['mode']in ('period','root') for r in A)
D={(r['word'],int(r['sign'])):r for r in A}
M=Counter();R=[]
for r in csv.DictReader(open('results/anon.csv')):
 s=int(r['wait_sign'])
 u,v=d.parse(r['X']),d.parse(r['Y'])
 for _ in range(int(r['delay'])):u,v=take((u,v),s)
 a,b=[canon(word(shift(z,1)[0]))for z in (u,v)]
 x,y=[D[w,s]for w in (a,b)]
 p,q=[Fraction(z['value'])for z in (x,y)]
 both=x['mode']==y['mode']=='root'
 category='both_grow_different'if both and p!=q else 'both_grow_equal' if both else 'one_periodic' if p!=q else 'both_periodic'
 R.append([r['X'],r['Y'],s,a,b,p,q,category])
 M[(s,category)]+=1
print('72 pairs, two schedules',M)
write('by_input','X Y sign hitX hitY kappaX kappaY type',R)
V=Counter()
for r in csv.DictReader(open('results/tail.csv')):
 V[(r['sign'],'equal' if r['valueX']==r['valueY'] else 'one_periodic' if 'period' in [r['modeX'],r['modeY']] else 'different')]+=1
print('48 distinct post-impulse pairs',V)
