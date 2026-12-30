"""Quotient by rotations for one A and/or one B. d = (A-B) mod n."""
def shift(z,s):
    n,d,a,b=z
    event=0
    if s<0:
        if a and b and d==0:a,b=(a+1)%3+1,(b+1)%3+1
        else:a,b=(0,2,1,3)[a],(0,2,1,3)[b]
        if a and b:d=(d+1)%n
    if a==b and a in (1,2):
        if not d:
            n+=1;d=n-1 if a==1 else 1
            event=a
        elif d==(n-1 if a==1 else 1):
            n-=1;d=0
            event=-a
    if s>0:
        if a and b:d=(d-1)%n
        if a and b and not d:a,b=a%3+1,b%3+1
        else:a,b=(0,2,1,3)[a],(0,2,1,3)[b]
    return (n,d,a,b),event
def words(n):
    for c in range(1,4):
        yield (n,0,c,0)
        yield (n,0,0,c)
    for d in range(n):
        for a in range(1,4):
            for b in range(1,4):yield (n,d,a,b)
def selected(n):
    for label,a,b,d in [('M1',1,0,0),('M2',0,1,0),('MC',2,2,0),('M3',1,1,0),('P12',1,1,n-1),('P21',1,1,1)]:
        if n==1 and label.startswith('P'):continue
        yield label,(n,d,a,b)
def predicted(n,label,s):
    if label in ('M1','M2'):return 0
    if n==2 and label=='P21':label='P12'
    if s==1:return 2 if label=='P21' else 1
    return dict(M3=n+1,MC=n-(n%2==0),P12=1,P21=n-1-(n%2==0))[label]
def family(n):
    return 'unit' if n==1 else ('even' if n%2==0 else 'odd')
def write(name,fields,rows):
    import csv
    from pathlib import Path
    with (Path(__file__).resolve().parent/'data'/name).open('w',newline='')as fp:
        t=csv.writer(fp,lineterminator='\n');t.writerow(fields.split());t.writerows(rows)
