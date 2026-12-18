from model import r
import csv,sys
from pathlib import Path
base=Path(__file__).resolve().parents[1];out=Path(sys.argv[1])
eps=(1,-1)
def R(x):return r.interact(r.r2(x),eps)
def U(x):return r.forward(x,eps)
def V(x):return r.backward(x,eps)
with (out/'checks/reversal.csv').open('w',newline='') as f:
    wr=csv.writer(f);wr.writerow(['id','length','length_R','T','invariant','named_checks','mismatches'])
    for bl in ('symm','pairs','main128X','main1024X'):
        for i,line in enumerate((base/'design'/f'{bl}.txt').read_text().splitlines()):
            idx,k,w,t,log=line.split()
            if bl!='symm' and i%2:continue
            x=r.named(tuple(int(a,16) for a in w))
            z=R(x);inv=r.equal(x,z)
            assert r.equal(R(z),x)
            if bl=='symm':assert inv
            T=6 if len(x)>128 else 24
            n=1
            for step,opp in ((U,V),(V,U)):
                a=x;b=z
                for j in range(T):
                    a=step(a);b=opp(b)
                    assert r.equal(R(a),b),(idx,j)
                    n+=1
            wr.writerow([idx,len(x),len(z),T,int(inv),n,0])
# Self-dual, active example. Test timings without reading event types.
with (out/'run/symm/events.csv').open() as f:
    rows=[a for a in csv.DictReader(f) if a['case']=='symm_3']
for s in ('-1','1'):
    x=sorted((int(a['t']),a['tag1'],a['tag2'],int(a['deck'])) for a in rows if a['ray']==s)
    for j,start in enumerate((1,6)):
        y=x[j::2]
        assert [a[0] for a in y]==list(range(start,257,7))
        assert len(set(a[1:3] for a in y))==1
        assert all(abs(v[3]-u[3])==1 for u,v in zip(y,y[1:]))
print('X named reversal OK. symm_3, both rays: contacts at 1+7j, 6+7j through 256; unit relative winding.')
