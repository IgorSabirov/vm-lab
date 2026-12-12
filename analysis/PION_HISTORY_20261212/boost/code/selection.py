"""Exploratory acceptance calculation using a separate decay construction."""
import numpy as np,json,csv,sys
from pathlib import Path
D=Path(sys.argv[1])
m=139.57039;m0=134.9768
E=np.sqrt(345**2+m*m)+np.sqrt(343**2+m*m)
b=2/E;g=(1-b*b)**(-.5)
e=E/(2*g);p=np.sqrt(e**2-m0**2)
def counts(R,a,n):
    # CDF = (z+1)/2 + a*(z^3-z)/4.
    u=R.uniform(-1,1,n);z=u.copy()
    for _ in range(7):
        z-=(z+.5*a*(z**3-z)-u)/(1+.5*a*(3*z*z-1))
    assert abs(z+.5*a*(z**3-z)-u).max()<1e-12
    # At fixed parent direction an orthogonal unit vector in its meridian
    # has z-component sqrt(1-z^2). Both photons always included.
    Z=np.column_stack([z,-z])
    c=R.uniform(-1,1,(n,2));phi=R.uniform(0,2*np.pi,(n,2))
    t=m0*np.sqrt((1-Z**2)*(1-c*c))*np.cos(phi)
    en=np.column_stack([e+p*c,e-p*c])/2
    kz=np.column_stack([(p+e*c)*Z+t,(p-e*c)*Z-t])/2
    def cut(sign,zz):
        E1=g*(en+sign*b*zz)
        return ((E1>30)&(abs(g*(zz+sign*b*en))<.9*E1)).all(axis=1)
    q,r=cut(1,kz),cut(-1,kz)
    assert np.array_equal(q,cut(-1,-kz)) and np.array_equal(r,cut(1,-kz))
    return [np.sum(q&r), np.sum(q&~r), np.sum(r&~q),np.sum(~(q|r))]
tot={}
with (D/'selection_blocks.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['model','block','both','plus_only','minus_only','neither'])
    for j,(model,a) in enumerate([('flat',0.),('P2',.8)]):
        rows=[]
        for i in range(100):
            R=np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261212,j,4,i])))
            row=counts(R,a,20000);rows.append(row);w.writerow([model,i,*row])
        n,p1,p2,z=np.array(rows).T
        top=p1+p2;bottom=2*n+top
        info=top.sum()/bottom.sum()
        se=(top-info*bottom).std(ddof=1)/bottom.mean()/np.sqrt(len(n))
        tot[model]=dict(both=int(n.sum()),plus_only=int(p1.sum()),minus_only=int(p2.sum()),
            neither=int(z.sum()),pass_rate=float(bottom.sum()/4e6),I_cond_bits=info,
            se=se,ci95=[info-1.984*se,info+1.984*se],opt_accuracy=(1+info)/2)
(D/'selection.json').write_text(json.dumps(tot,indent=2)+'\n')
print(tot)

