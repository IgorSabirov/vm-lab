from matched import match_first,innovation2
from math import isclose
import csv,sys
def model(a,b):
    return a**4.5/b**2, a**3/b**4
rows=list(match_first(model,[.95,.99,1.,1.01,1.05],lambda _: (.75,1.25),1.,1e-11))
for row in rows:
    a=row['a']
    assert isclose(row['b'],a**2.25,rel_tol=1e-12)
    assert isclose(row['secondary'],a**(-6),rel_tol=1e-12)
with open(sys.argv[1]+'/matched.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
# The second readout adds no discrimination if it repeats the conditional mean.
assert innovation2((2,1),((4,2),(2,2)))==(1.,0.,1.)
assert innovation2((0,1),((4,2),(2,2)))==(0.,1.,1.)
try: innovation2((2,1),((1,1),(1,1)))
except ValueError: pass
else: raise AssertionError('singular covariance')
try: list(match_first(lambda a,b: (1 if b>0 else -1,0),[0],lambda _:(-1,1),0.,1e-10))
except ArithmeticError: pass
else: raise AssertionError('jump accepted as a zero')
print('OK: independently matched 5 points, checked redundant/novel readouts, rejected singular noise and jump.')
