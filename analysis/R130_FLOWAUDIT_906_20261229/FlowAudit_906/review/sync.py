"""Are the 66 V/G forward size histories equal only up to t=256?"""
from discover import *
from induct import Aff
def selected():
    with gzip.open(root/'split_release/factorial/data/first.csv.gz','rt') as f:
        for r in csv.DictReader(f):
            if r['sign']=='1' and r['V_G']=='0':yield r['word']
def test(w):
    ans=discover(w,1,'G',32768)
    i,attempts,pre,t0,r,g,b,d,h,kind,value=ans
    if kind!='root':return [w,kind,value]
    p,z=start(w,1)
    v=z;clock=0
    def dual(z,v):
        assert z[:2]==v[:2]
        for ia in range(p):
            for ib in range(p,len(z[1])):
                if z[1][ia]==z[1][ib]:
                    assert (z[2][ia],z[2][ib])==(v[2][ia],v[2][ib])
        setlaw('G');dt,y,ka=tick(z,p,1)
        setlaw('V');du,u,kb=tick(v,p,1)
        assert dt==du and y[:2]==u[:2] and ka==kb
        return y,u,dt
    for _ in range(pre):z,v,dt=dual(z,v);clock+=dt
    assert clock==t0
    z0,v0=z,v
    for _ in range(r):z,v,dt=dual(z,v)
    assert z[2]==z0[2] and v[2]==v0[2]
    dx=[y-x for x,y in zip(z0[1],z[1])]
    def formal(y):return (Aff(y[0],g),tuple(Aff(x,m) for x,m in zip(y[1],dx)),y[2])
    z1,v1=formal(z),formal(v)
    z,v=formal(z0),formal(v0)
    for _ in range(r):z,v,dt=dual(z,v)
    assert z==z1 and v==v1
    return [w,kind,value,p,len(z[1])-p,t0,r,g,b,d,h]
if __name__=='__main__':
    with open(sys.argv[1],'w') as f:
        out=csv.writer(f);out.writerow('word mode value p q t0 steps g b d h'.split())
        for w in selected():
            row=test(w);print(*row,flush=True);out.writerow(row)
