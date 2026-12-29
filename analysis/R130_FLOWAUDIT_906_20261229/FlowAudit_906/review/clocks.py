"""Block-free estimates, exact counters and a family at fixed density."""
import csv,sys,json
from pathlib import Path
from collections import Counter,defaultdict
from fractions import Fraction as F
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'split_release/laws'))
import dense
d=Path(sys.argv[1])
def cases():
    return csv.DictReader((root/'auditdiv/out/tails.csv').open())
def key(r):return tuple(r[t]for t in ['cohort','word','sign','A','B'])
tails={key(r):r for r in cases()}
def mergecount():
    assert len(tails)==1098
    ctr=Counter();hits=0
    with (d/'counting.csv').open('w') as f:
        out=csv.writer(f);out.writerow('cohort word sign A B g h m c rT DT hidden_per_lag_plus_visible_passages corrected true'.split())
        for r in tails.values():
            ctr[r['status']]+=1
            if r['status']!='active':continue
            ell=list(map(int,r['turns'].split()))
            m=int(r['m']);h=int(r['h']);lag=int(r['rT']);D=int(r['DT'])
            assert len(ell)==m and all(ell[i]==ell[(i+lag)%m]for i in range(m))
            j=sum(ell[:lag]);assert j*m==lag*h and F(D,j*j)==F(r['kappa'])
            hits+=1;out.writerow([*key(r),r['g'],h,m,r['c'],lag,D,j,F(D,j*j),r['kappa']])
    assert hits==999 and ctr==Counter(active=999,bounded=42,silent=57)
def calendartest():
    stats=defaultdict(list);saw=set();cal={}
    for l in map(json.loads,(root/'auditdiv/out/calendars.jsonl').open()):cal[tuple(map(str,l['key']))]=l
    def generate(l,ch,size):
        a,b,d=l['anchor'],l['b'],l['d']
        u=[r[0]for r in l['pre'+ch]];events=l[ch]
        k=0
        while events and len(u)<size:
            base=a+b*k+d*k*(k-1)//2
            u.extend(base+v+x*k for v,x,c in events);k+=1
        return u[:size]
    f=csv.reader((root/'split_release/data/timestamps.csv').open());next(f)
    events=0;rr=0
    for g,w,l,sg,i,j,ch,*ts in f:
        if l!='G':continue
        k=(g,w,sg,i,j)
        e=list(map(int,ts));assert e==generate(cal[k],ch,len(e))
        events+=len(e);rr+=1
        if ch!='E':continue
        assert k not in saw;saw.add(k);kap=F(tails[k]['kappa'])
        if not kap:continue
        for N in [16,64,128,256,512,1024]:
            index=N-2
            a=e[index];b=e[index+1];gap=b-a
            vals=[F(gap*gap,2*a),F(2*a,index*index),F(gap-(e[1]-e[0]),index)]
            for method,y in zip(['interval','clock','mean_d2'],vals):stats[method,N].append(abs(y/kap-1))
    assert len(saw)==1098 and rr==2196
    print('all stored G timestamps cross-checked',events,'in',rr,'records')
    with (d/'finite.csv').open('w')as f:
        out=csv.writer(f);out.writerow('method N pairs median_rel_error p90_rel_error maximum_rel_error exact within_1pct within_5pct within_10pct'.split())
        for (m,N),row in sorted(stats.items()):
            row.sort();n=len(row);assert n==1056
            out.writerow([m,N,n,float((row[n//2-1]+row[n//2])/2),float(row[(9*n+9)//10-1]),float(row[-1]),row.count(0),*[sum(x<=F(i,100)for x in row)for i in [1,5,10]]])
def delay():
    with (d/'delay.csv').open('w')as f:
        out=csv.writer(f);out.writerow('m length first_F_Y first_S_G F_end Y_end S_end G_end'.split())
        for m in list(range(1,33))+[40,64,128,256]:
            w='2'*m+'0'*(2*m)+'1'*m+'0'*(2*m)
            L={}
            for l in 'FYSG':
                dense.law=l;z=dense.parse(w);ls=[len(z)]
                for t in range(2*m+3):
                    _,z=dense.step(z,1);ls.append(len(z))
                assert ls[:-1]==[6*m]*(2*m+2)+[6*m+1]
                L[l]=len(z)
            assert list(L.values())==[6*m+1+2*(m>1),6*m+2,6*m+2,6*m+1]
            out.writerow([m,6*m,2*m+3,2*m+3,*L.values()])
if __name__=='__main__':mergecount();calendartest();delay()
