"""Test the tail formula from unlabelled event times produced by the bit-set simulator."""
from rings import *
from itertools import product
def predict22(t,L,n):
    x,y,z=t
    if y-x<=2*(L+4)-3: return x+y-z+L+n
    return y+z-x+1
def periods(out):
    stats=Counter()
    with (out/'recurrence.csv').open('w') as f:
        wr=csv.writer(f);wr.writerow('word p q gcd P first_index tail_tests aligned_tests coprime_tests 22tests short_formula_offphase_failures'.split())
        for L in range(1,6):
            for w,_ in necklaces(L):
                s=state(w)
                if not(s[1] and s[2]) or merges(s):continue
                p,q=s[1].bit_count(),s[2].bit_count()
                g=gcd(p,q);P=p*q;mu=(P-p-q+g)//2
                n0=(2*(L+P)+2)*P
                E=evts(w,n0+6*P+3)
                a=c=k=bad=0
                for n in range(n0,n0+4*P):
                    # Index within group inferred only from earlier gaps; no labels.
                    if g==1:
                        r=0
                    else:
                        j=next(h for h in range(1,g+1) if E[n+h]-E[n+h-1]>2*(L+P)-3)
                        r=g-j
                    assert E[n+P]==E[n]+L+n+mu-r,(w,n,r)
                    assert E[n+2*P]-2*E[n+P]+E[n]==P
                    ok=sum(E[n+q:n+q+p])-sum(E[n:n+p])==L+n
                    if r==0:
                        assert ok,(w,n)
                        a+=1
                    elif not ok:bad+=1
                    if g==1:c+=1
                    if p==q==2:
                        assert predict22(E[n:n+3],L,n)==E[n+3]
                        k+=1
                wr.writerow([w,p,q,g,P,n0,4*P,a,c,k,bad])
                stats.update(dict(classes=1,general=4*P,aligned=a,coprime=c,two_two=k,offphase_rejections=bad))
    print(stats)
    e1,e2=(evts(w,129) for w in ['0033','0303'])
    for m in range(32):
        t=2*m*m+3*m
        assert e1[4*m:4*m+4]==[t,t,t+2*m+1,t+2*m+3]
        assert e2[4*m:4*m+4]==[t,t,t+2*m+2,t+2*m+2]
    print('22, n=72',e1[72:76],e2[72:76])
    return stats

def lower(out):
    """Use two separated blocks, with last independent observation altered."""
    with (out/'lower.csv').open('w') as f:
        wr=csv.writer(f);wr.writerow('p q L n w1 w2 shared_length shared_times next1 next2'.split())
        for p,q in product(range(1,7),repeat=2):
            if gcd(p,q)!=1:continue
            # b sites 0..q-1, a sites q..q+p-1, each separated by three.
            P=p*q;L=3*(p+q);d=p+q-1
            n0=(2*(L+P)+2)*P
            def build(vertices):
                w=['0']*L
                for j in range(p+q):
                    w[3*j+int(j in vertices)]='2' if j<q else '1'
                return ''.join(w)
            # b labels i=1..q. a labels j=0..p-1. alpha=pq.
            def edge(n):
                u=n+(p-1)*(q-1)//2-P
                i=(-u*pow(p,-1,q))%q if q>1 else 0
                j=(u*pow(q,-1,p))%p if p>1 else 0
                return (i-1)%q,q+j
            edges=[edge(n0+k) for k in range(d)]
            comp={edges[-1][0]}
            for _ in range(d):
                for x,y in edges[:-1]:
                    if x in comp or y in comp:comp.update([x,y])
            assert edges[-1][1] not in comp
            w1,w2=build(set()),build(comp)
            a,b=(evts(w,n0+d)[n0:n0+d] for w in [w1,w2])
            assert a[:-1]==b[:-1] and a[-1]!=b[-1],(p,q,w1,w2,a,b)
            wr.writerow([p,q,L,n0,w1,w2,d-1,' '.join(map(str,a[:-1])),a[-1],b[-1]])
if __name__=='__main__':
    out=Path(sys.argv[1]);stats=periods(out);lower(out)
    (out/'memory.json').write_text(json.dumps(stats,indent=2)+'\n')
