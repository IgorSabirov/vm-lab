"""A pair with three co-locations in its entire G inverse branch."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent/'input'))
from affine import start,tick,prove
from covers import parse,step
z=parse('1323');T=[]
for t in range(35):
    y,z=step(z,-1)
    if any(a==b==2 for v,a,b in y):T.append(t)
p,x=start('1323',-1);t=0
while t<35:dt,x,_=tick(x,p,-1);t+=dt
assert t==35 and T==[7,8,20] and p==3
x0=x
for i in range(8):dt,x,_=tick(x,p,-1);t+=dt
a=prove(x0,x,8,p,-1)
assert a['passages_per_pair']==1 and a['contacts'][8]==[] and a['kappa']=='2'
print('1323 inverse A2 B2:',T,'and no later T. One E per block. kappa=2.')
