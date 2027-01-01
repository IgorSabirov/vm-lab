from pathlib import Path
import sys,csv
D=Path(sys.argv[1]);H=60
with open(D/'M0.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow('pairing window horizon sum_first lasting_wait A_open B_open route_open exactly_one_blocked both_blocked'.split())
    a=[10,20,30,40]
    for label,b in [('opposite',a[::-1]),('same',a)]:
        for L in (15,60):
            da=db=ok=one=zero=0
            for x,y in zip(a,b):
                for j in range(H):
                    A=x<=j<x+L;B=y<=j<y+L
                    da+=A;db+=B;ok+=A and B;one+=A!=B;zero+=not(A or B)
            assert 2*ok==da+db-one and ok+one+zero==240
            assert ok==sum(max(0,min(x+L,y+L,H)-max(x,y)) for x,y in zip(a,b))
            w.writerow([label,L,H,sum(max(x,y) for x,y in zip(a,b)) if L==60 else '',4*H-ok,da,db,ok,one,zero])
