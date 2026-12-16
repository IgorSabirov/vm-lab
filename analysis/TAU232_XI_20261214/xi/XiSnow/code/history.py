import csv,sys
from collections import defaultdict,Counter
from pathlib import Path
D=Path(sys.argv[1])
r1={(row['n'],row['mask']):row for row in csv.DictReader(open(D/'X1.csv'))}
H=defaultdict(list)
for row in csv.DictReader(open(D/'X2.csv')):
    n=int(row['n']);B=int(row['mask']);C=sum(1<<int(j) for j in row['F'].split())
    origin=r1[str(n),str(B)]
    H[n,B|C].append((B,C,int(row['return']),origin['state_at_2n'],int(origin['fixed_and_visible'])))
count=Counter()
with open(D/'Xhistory.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow('n final_mask possible_initial_masks multiplicity opposite_contrasts visible'.split())
    for (n,b),rows in H.items():
        assert len(rows) in (1,2)
        assert all(x[2]==len(rows)-1 for x in rows)
        if len(rows)==2:
            assert rows[0][0]==rows[1][1] and rows[1][0]==rows[0][1]
            assert all(c!=d for c,d in zip(rows[0][3],rows[1][3]))
        w.writerow([n,b,' '.join(str(x[0]) for x in rows),len(rows),len(rows)-1,rows[0][-1]])
        count[len(rows),rows[0][-1]]+=1
print(len(H),count)
