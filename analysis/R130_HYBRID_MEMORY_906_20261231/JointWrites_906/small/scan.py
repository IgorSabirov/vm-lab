from verify import *
import csv
for path in ('matches.csv','m5.csv'):
 for r in csv.DictReader(open(path)):
    d=int(r['sign']);lag=int(r['first_I'])
    if r['single_break_all']!='1' or not lag or int(r['first_dN'])<0 or int(r['distinct_cells'])<2:continue
    pre=parse(r['pre'])
    tags=[a for cell in pre for a,c in cell if a and locate(pre,a)[1] and (c==3)!=(MEET[d][c]==3)]
    use=[a for k,a in enumerate(tags) if (1<<k)&int(r['mask'])]
    z=L(pre,d)
    y=alt(pre,d,use)
    assert word(y)==r['alt']
    contacts={a:[] for a in use}
    for i,(u,v) in enumerate(zip(rows(z,d),rows(y,d))):
        if i==lag:
            print(d,r['pre'],lag,use,u[2]^v[2],contacts);break
        for a in use:
            p=locate(u[-1],a)[1]
            if p:contacts[a].append(p)
