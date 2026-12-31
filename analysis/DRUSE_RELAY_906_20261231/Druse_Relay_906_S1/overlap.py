from stats import *
from math import prod
def involved(rows):
    return {int(i)for r in rows for i in [r['center'],*r['sites'].split()]}
def compare(c):
    base=c/'results'
    tables={s:group(read(base/('fixed_'+s+'.csv'))) for s in ('large','largeH','S1')}
    d=group(read(Path('results/branches.csv')))
    z=[]
    for k,r in sorted(d.items()):
        p,q=sorted(r,key=lambda u:-int(u['h']))
        A,B=[set(x['final_ids'].split()) for x in (p,q)]
        u,v=[involved(tables[s][k])for s in ('large','largeH' if k[1]=='0' else 'S1')]
        def p0(a,b):return prod((1450-len(a)-i)/(1450-i) for i in range(len(b)))
        z.append(dict(root=k[0],b=k[1],j=k[2],Y4=len(A),Y2=len(B),common=len(A&B),expected=len(A)*len(B)/1450,pzero=p0(A,B),all4=len(u),all2=len(v),bothsites=len(u&v),expected_sites=len(u)*len(v)/1450,common_site_ids=join(u&v)))
    out('overlap',z)
    print('ID expectation, observed, probability of none',sum(r['expected']for r in z),sum(r['common']for r in z),prod(r['pzero']for r in z))
    print('sites',sum(r['expected_sites']for r in z),sum(r['bothsites']for r in z))
if __name__=='__main__':compare(Path(sys.argv[1]))
