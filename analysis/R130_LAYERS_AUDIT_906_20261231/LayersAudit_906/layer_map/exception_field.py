"""One fixed E-only certificate per case. Test infimum over arbitrary free waits before correction."""
from pathlib import Path
exec((Path(__file__).parent/'execute.py').read_text().split('rows=[];no=')[0])
import mpmath as mp
mp.mp.dps=60
r=mp.exp(1j);z=r**72
def value(t):
    x=0
    for v in t:x=r*x+v
    return (r-1)*x/2
def correlation(p):
    return [sum(x*y for x,y in zip(p,p[j:])) for j in range(len(p))]
stats=[];test=C.Counter()
for row in read(out/'optimal_checked.csv'):
    i=int(row['row']);datum=raw[i];a=decode(datum['preI']);u=v=decode(datum['other'])
    plan={}
    for m in row['program'].strip('/').split('/'):
        when,s=m.split('@');plan[int(when)]=[(int(k),p) for k,p in re.findall(r'(\d+)([AB])',s)]
    F=[];B=[]
    for t in range(72):
        b,e,_=next_frame(a);q,h,_=next_frame(u);p,k,_=next_frame(v)
        assert e==h==k
        if t in plan:p=apply_post(p,plan[t])
        F.append((len(u)-len(q))-(len(a)-len(b)))
        B.append((len(v)-len(p))-(len(a)-len(b)))
        a,u,v=b,q,p
    assert same(a,v) and any(F) and any(B) and F!=B
    C0=value(B)+z*value(F)/(1-z);rho=abs(value(F)/(1-z))
    inf=abs(abs(C0)-rho)
    whole=[x-y for x,y in zip(F,B)]+B
    exact=correlation(whole)==correlation(F+[0]*72)
    assert (inf<mp.mpf('1e-48'))==exact
    test[exact]+=1;stats.append([i,int(exact),float(inf),float(abs(value(B))),' '.join(map(str,F)),' '.join(map(str,B))])
write('exception_field.csv','row zero_infimum infimum no_wait free_delta correction_delta',stats)
print('zero?',test,'min nonzero and max',min((q[2] for q in stats if not q[1]),default=0),max(q[2] for q in stats))
