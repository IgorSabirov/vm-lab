import induct as I,csv,sys
from pathlib import Path
I.setlaw('G')
def run(w,s,t,r):
    p,z=I.start(w,s);u=0
    while u<t:
        a,z,_=I.tick(z,p,s);u+=a
    assert u==t
    h=z
    for _ in range(r):
        a,z,_=I.tick(z,p,s)
    v=I.prove(h,z,r,p,s)
    return [w,s,t,r,*[v[k]for k in ('duration0','duration_slope','delta_L','passages_per_pair','kappa')]]
if __name__=='__main__':
    with (Path(sys.argv[1])/'anchors.csv').open('w')as f:
        rows=csv.writer(f,lineterminator='\n')
        rows.writerow('word sign anchor steps tau beta g passages kappa'.split())
        for w,s,t,r in [('42DB0',1,5615,1008),('42DB0',-1,301,543),('6EC',1,733,262),('6EC',-1,829,772)]:
            rows.writerow(run(w,s,t,r))
