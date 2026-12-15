"""Independent check on cycles of lengths 3 through 12, using directed bonds only."""
from pathlib import Path
from itertools import product
import csv,sys
out=Path(sys.argv[1])
out.mkdir(exist_ok=False,parents=True)
def lengths(n,k):
    bonds={(a,b) for a in range(n) for b in ((a+1)%n,(a-1)%n)}
    sizes=[]
    while bonds:
        a,b=min(bonds)
        size=0
        while (a,b) in bonds:
            bonds.remove((a,b));size+=1
            a,b=b,(a if k&(1<<b) else (2*b-a)%n)
        sizes.append(size)
    return sorted(sizes)
def formula(n,k):
    switches=[j for j in range(n) if k&(1<<j)]
    if not switches:return [n,n]
    return sorted(2*(b-a) for a,b in zip(switches,switches[1:]+[switches[0]+n]))
def fmt(x):return '+'.join(map(str,x))
total=0
with (out/'all.csv').open('w',newline='') as f,(out/'summary.csv').open('w',newline='') as s:
    writer=csv.writer(f,lineterminator='\n');w=csv.writer(s,lineterminator='\n')
    writer.writerow('n mask actual predicted whole successful_changes'.split())
    w.writerow('n rules complete universal local_tests'.split())
    for n in range(3,13):
        calc={k:lengths(n,k) for k in range(2**n)}
        complete=universal=0
        for k,lens in calc.items():
            actual=sum(len(calc[k^(1<<a)])==1 for a in range(n))
            predicted=sum((k^(1<<a)).bit_count()==1 for a in range(n))
            if formula(n,k)!=lens or actual!=predicted or (actual==n)!=(k==0):raise ValueError((n,k,lens))
            if len(lens)==1:complete+=1
            if actual==n:universal+=1
            writer.writerow([n,format(k,'0%db'%n)[::-1],fmt(lens),fmt(formula(n,k)),int(len(lens)==1),actual])
        if complete!=n or universal!=1:raise ValueError('count mismatch')
        total+=len(calc)
        w.writerow([n,len(calc),complete,universal,n*len(calc)])
        print(n,len(calc),complete,universal,n*len(calc))
print('Total',total)
