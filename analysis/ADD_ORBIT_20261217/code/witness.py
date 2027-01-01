from native import expanded,Counter,root,csv
from model import r
w=(0,6,9,0,15);eps=(1,-1)
# Direct (unfolded) runs without using the primary simulator's sheet updates.
def check(cover,path,name,w,T):
    obs=Counter()
    for a in csv.DictReader((root/path).open()):
        if a['case']!=name or int(a['t'])>T:continue
        side,t,x,y,d,v=[int(a[k]) for k in ('ray','t','tag1','tag2','deck','kind')]
        obs[side,t,x,y,d%cover,v]+=cover
    k='X' if name=='x62' else 'A'
    truth=expanded(w,k,1,T,cover)+expanded(w,k,-1,T,cover)
    assert truth==obs
    print(name,cover,T,sum(truth.values()),'events agree')
for copies in (2,3):
    check(copies,'extra/events.csv','x62',w,64)
    check(copies,'run/r131/events.csv','r131_0',tuple(map(int,'111111221212222222112121')),160)
# Exact pathwise symmetry, including all names.
x=r.named(w);y=x
for j in range(65):
    assert r.equal(r.interact(r.r2(x),eps),y)
    x=r.forward(x,eps);y=r.backward(y,eps)
print('65 exact named equalities x62')
