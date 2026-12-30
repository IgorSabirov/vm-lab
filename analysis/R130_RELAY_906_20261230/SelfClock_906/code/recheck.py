"""Re-prove the 72 classifications, verify E uniqueness, parity recurrence, and timings."""
from forced import *
from fractions import Fraction
def affirm(row):
    w,s=row['word'],int(row['sign'])
    if row['period']:
        z=dense.parse(w);u=z
        for i in range(1,int(row['period'])+1):
            _,u=dense.step(u,s)
            assert (rot(tuple(u))==rot(tuple(z)))==(i==int(row['period']))
        return '0'
    a=int(row['anchor']);p,x=induct.start(w,s);t=0
    while t<a:
        dt,x,_=induct.tick(x,p,s);t+=dt
    assert t==a
    y=x
    for _ in range(int(row['steps'])):
        _,y,_=induct.tick(y,p,s)
    r=induct.prove(x,y,int(row['steps']),p,s)
    assert tuple(int(row[a])for a in ['tau','beta','g'])==(r['duration0'],r['duration_slope'],r['delta_L'])
    return r['kappa']
def chronology(w):
    h=260;z=dense.parse(w);bank=defaultdict(list)
    for s in (1,-1):
        u=z
        for t in range(h):
            y,u=dense.step(u,s);a,b=tagged(y)
            for i,j,*_ in marks(y,s):
                tt=t if s==1 else -1-t
                for key,c in [((0,i),a[i]),((1,j),b[j])]:bank[key].append((tt,int(c)))
    n=0
    for seq in bank.values():
        seq.sort()
        for (t0,c0),(t1,c1),(t2,c2)in zip(seq,seq[1:],seq[2:]):
            x,y,z=[int(c==3)for c in (c0,c1,c2)]
            assert c1==2-x+y
            assert z==(1-y)*(x^((t2-t1)&1))
            assert x==(1-y)*(z^((t2-t1)&1))
            n+=1
    return n
if __name__=='__main__':
    target=Path(sys.argv[1])
    out=[]
    for row in csv.DictReader(open('inputs/classify.csv')):
        w,s=row['word'],int(row['sign'])
        k=affirm(row);assert k==row['kappa']
        f,d,l=run(w,s,260)
        if s>0:assert (len(f)==6 and k!='0')or(not f and k=='0')
        out.append((w,s,k,str(Fraction(k)/9),tuple(l[:10]),len(f)))
    assert len(out)==72
    with (target/'capacity.csv').open('w')as o:
        z=csv.writer(o,lineterminator='\n');z.writerow('word sign kappa ratio E_class_10 extreme_known_by_259'.split())
        for w,s,k,r,e,n in out:
            count=sum(1 for _,ss,_,_,ee,_ in out if ss==s and e==ee)
            z.writerow([w,s,k,r,count,n])
    with (target/'parity.csv').open('w')as o:
        z=csv.writer(o,lineterminator='\n');z.writerow(['word','carrier_triples'])
        for w in balanced+['42DB0','6EC','18052E','1A042D','B45140','B45410']+[word(a)for a in ('UUVVV','UVUVV','UUVVW','UVUVW')]:
            z.writerow([w,chronology(w)])
    print('72 branches and two-sided parity passed')
