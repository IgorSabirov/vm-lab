"""Certificate counts for six laws, verified by an independent tick-by-tick calculation."""
from port import *
from fractions import Fraction as Q
from collections import defaultdict
import json
base=Path(__file__).resolve().parents[1]/'inputs'
sys.path.insert(0,str(base/'review/split_release/laws'))
import induct as I
def names(w):return word([int(i,16)for i in w])
def state(y,c,s):
    where={j:i for i,row in enumerate(y)for j in row if j!=None}
    order=sorted(c,key=lambda j:(j<0,abs(j)))
    return (len(y),tuple(s*(where[j]-where[-1])%len(y) for j in order),tuple(c[j] for j in order))
def run(w,s,l,anchor,b):
    z,c=names(w);r=rules[l]
    if s<0:r=tuple(inv(f) for f in r)
    count=[0]*4; cross=Counter();t1=t2=0
    for t in range(anchor+b+1):
        if s<0:c=colour(z,c,r);z=shift(z,-1)
        if t==anchor:first=state(z,c,s)
        if t==anchor+b:return first,state(z,c,s),count,cross,t1,t2
        y,ep,n=rewrite(z,c,s)
        if t>=anchor:
            count=[a+h for a,h in zip(count,n)];cross.update(ep)
            t1+=len(coinc(z))//2;t2+=len(coinc(y))//2
        if s>0:z=shift(y,1);c=colour(z,c,r)
        else:z=y
def records(L):
    return list(csv.DictReader((base/L).open()))
def blocks(out):
    dataset=[];compare=[]; values={}
    for l in rules:
        I.setlaw(l)
        for r in json.load((base/'originals'/(l+'_certificates.json')).open()):
            w,s,a=r['word'],r['sign'],r['anchor'];b=r.get('duration0',r.get('bounded_period'))
            x,y,counts,cross,t1,t2=run(w,s,l,a,b)
            assert json.loads(json.dumps(x))==r['state']
            p=r['p'];q=len(x[1])-p;P=p*q
            g=y[0]-x[0];o,i,m,j=counts
            assert g==t1-t2==o+i-m-j
            if 'bounded_period' in r:
                assert x==y
                mode='period';value='T='+str(b);d=0
                target=counts
            else:
                cert=I.prove(x,y,r['period_blocks'],p,s)
                for k,v in cert.items():assert v==r[k],(w,s,l,k)
                d=cert['duration_slope'];target=cert['counts']
                if d:
                    mode='root';value=cert['kappa']
                    assert len(cross)==P and len(set(cross.values()))==1
                    assert Q(g*P,sum(cross.values()))==Q(value)
                else:
                    mode='linear';value='v='+str(Q(g,b))
            saved=next(v[l] for v in records('main.csv') if v['word']==w and int(v['sign'])==s)
            assert saved==value and counts==target
            values[w,s,l]=value
            J=sum(cross.values())
            dataset.append([w,s,l,mode,value,a,b,d,P,*counts,t1,J,t2,g,Q(g,J)if J else '',Q(i-j,J)if J else '',Q(o-m,J)if J else ''])
            if mode!='period':
                for k,h,z in zip(['s_out','s_in','m_out','m_in','g','b','d'],target+[r['delta_L'],b,d],counts+[g,b,d]):
                    assert h==z
                    compare.append(['block',w,s,l,k,h,z,abs(h-z),0,'OK'])
            else:compare.append(['block',w,s,l,'return_at_period',b,b,0,0,'OK'])
    assert len(dataset)==84
    table(out,'main_blocks','word sign rule mode coefficient anchor b d P s_out s_in m_out m_in T_in J T_out growth per_passage approaching_net receding_net',dataset)
    table(out,'comparison','claim word sign rule quantity certificate recalculated absolute_error tolerance status',compare)
    extra=[]
    for row in records('blindblocks.csv'):
        if row['law']!='G' or row['mode']!='root':continue
        I.setlaw('G');w=row['word'];s=int(row['sign']);p,x=I.start(w,s)
        a=int(row['anchor_step']);b=int(row['block_steps'])
        t=0
        for _ in range(a):
            dt,x,_=I.tick(x,p,s);t+=dt
        assert t==int(row['anchor_t'])
        y=x
        for _ in range(b):_,y,_=I.tick(y,p,s)
        z=I.prove(x,y,b,p,s);o,i,m,j=z['counts']
        assert row['value']==z['kappa']
        extra.append([w,s,z['kappa'],z['passages_per_pair'],o,i,m,j,i-j,o-m])
    table(out,'g_split','word sign kappa h s_out s_in m_out m_in approaching receding',extra)
    print(len(extra),'G root certificates. Unequal net terms:',[e for e in extra if e[-2]!=e[-1]])
    assert len(extra)==148
    print(len(dataset),'main branches',sum(z[5]+z[6] for z in dataset),'dense steps. All checks matched.')
def cuts(out):
    rows=[]; filters=Counter()
    for a,b in itertools.product(itertools.permutations((1,2,3)),repeat=2):
        perm=lambda f:''.join(map(str,f))
        facts=(a.index(2)==b.index(2),a!=b,b[1]!=2,a[0]!=1,all(a[a[i]-1]==i+1 for i in range(3)))
        for k in range(6):filters[k]+=int(all(facts[:k]))
        rows.append([perm(a),perm(b),*map(int,facts),int(all(facts))])
    assert [r[0:2]for r in rows if r[-1]]==[['213','231']]
    for i in range(2,7):assert any(not r[i] and sum(r[2:7])==4 for r in rows)
    print('remaining after each filter',[filters[i] for i in range(6)])
    table(out,'selection','solo contact E_sufficient distinct pass_plus pass_minus free_square_ID selected',rows)
    inp=records('summary.csv');paired=records('paired.csv');rows=[]
    for s,t in itertools.product([1,-1],[64,128,256]):
        D={r['law']:r for r in inp if int(r['sign'])==s and int(r['T'])==t}
        for ct in ('S-F','G-S','G-F','G-S-V+Y','G-X-V+F'):
            signs=[1]+[1 if i=='+'else -1 for i in ct if i in '+-']
            maps=[i for i in ct if i.isalpha()]
            def dv(label):return sum(a*int(D[l][label]) for a,l in zip(signs,maps))
            p=next(r for r in paired if int(r['sign'])==s and int(r['T'])==t and r['contrast']==ct)
            g=dv('sumL');o=dv('splits');m=dv('merges')
            assert g==o-m==int(p['sum_D_L']) and o==int(p['sum_D_split']) and m==int(p['sum_D_merge'])
            rows.append([s,t,ct,o,m,g,Q(g,int(p['N'])),p['shorter'],p['same'],p['longer']])
    table(out,'contrasts','sign t contrast splits merges delta mean_delta_exact negative equal positive',rows)
if __name__=='__main__':
    assert __debug__
    dst=Path(sys.argv[1]);dst.mkdir(exist_ok=True,parents=True)
    cuts(dst);blocks(dst)
