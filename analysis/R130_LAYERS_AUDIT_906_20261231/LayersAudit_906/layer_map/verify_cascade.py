from pathlib import Path
exec((Path(__file__).parent/'execute.py').read_text().split('rows=[];no=')[0])
def simulate(i,record,horizon,loop=False):
    a=decode(raw[i]['preI']);u=v=decode(raw[i]['other']);plan={}
    for m in record.strip('/').split('/'):
        when,s=m.split('@');plan[int(when)]=[(int(k),p) for k,p in re.findall(r'(\d+)([AB])',s)]
    assert min(plan)>0 and max(plan)<horizon
    F=[];B=[];first=None
    for t in range(horizon+72):
        b,e,_=next_frame(a);q,h,_=next_frame(u);p,k,_=next_frame(v)
        assert e==h==k
        if t in plan:p=apply_post(p,plan[t])
        if t<horizon:
            F.append((len(u)-len(q))-(len(a)-len(b)))
            B.append((len(v)-len(p))-(len(a)-len(b)))
        a,u,v=b,q,p
        if t+1>=horizon:assert same(u if loop else a,v)
        if not loop and same(a,v) and t>=max(plan) and first is None:first=t+1
    return F,B,first
cases=[]
for datum in read(out/'cascade.csv'):
    i=int(datum['row']);j=int(datum['phase'])
    F,B,T=simulate(i,datum['plan'],144)
    assert B[:j]==F[:j] and not any(B[j:]) and F[:72]==F[72:]
    p=36 if F[:36]==F[36:72] else 72
    assert any(F) and B[:p]==F[:p] and not any(B[p:])
    r=cmath.exp(1j);field=0j
    for v in B:field=r*field+(r-1)*v/2
    # Waiting n complete periods plus this correction amounts to 72*n+p nonzero-drive history slots.
    n=min(range(100001),key=lambda n:abs(math.sin(36*n+p/2))) if not any(z[1]==p for z in cases) else next(z[5] for z in cases if z[1]==p)
    cases.append([i,p,j,T,abs(field),n,abs(field)*abs(math.sin(36*n+p/2)/math.sin(p/2))])
assert len(cases)==567
write('cascade_checked.csv','row period switch_at returned no_wait wait residual',cases)
print(C.Counter((z[1],z[5]) for z in cases),max(z[-1] for z in cases),max(z[3] for z in cases))
