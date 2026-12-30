from clock import records
from aliases import *
from random import Random
from itertools import product
def run(w,s,h):
    z=dense.parse(w)
    db={(i,j,k):(t,a,b,H) for t,i,j,k,a,b,base,x,y,H,*_ in records(w,s,h)}
    p=sum(a!=None for _,a,b in z);q=sum(b!=None for _,a,b in z)
    seen=Counter();wait=set();last=max(t for t,a,b,H in db.values());ct=0
    for t in range(last+1):
        y,z=dense.step(z,s)
        A={i:verify.decode(m)[0]for m,i,j in y if i!=None}
        B={j:verify.decode(m)[1]for m,i,j in y if j!=None}
        here={(i,j)for m,i,j in y if i!=None and j!=None}
        event={(i,j)for i,j,a,b in marks(y,s)}
        for i,j in event:
            k=seen[i,j];seen[i,j]+=1
            if k<h:
                true=(t,A[i],B[j],int((i,j)in wait)-int((i,j)not in here))
                assert db[i,j,k]==true,(w,s,i,j,k,db[i,j,k],true)
                ct+=1
        wait=here-event
    assert ct==p*q*h
    return last+1,ct
if __name__=='__main__':
    out=Path(sys.argv[1])
    rows=[];sample=[]
    for w in ['7BC','B7C','18052E','1A042D','491550','495550','494550','F4128','3','C','7','1A0','33','494550491550495550']:
        for s in [1,-1]:
            sample.append([w,s,8,*run(w,s,8)])
    for n in range(1,5):
        for s in [1,-1]:
            ncase=ticks=events=0
            for i in range(16**n):
                w=f'{i:0{n}X}'
                m=0
                for a in w:m|=int(a,16)
                if not(m&5 and m&10):continue
                try:a,b=run(w,s,3)
                except Exception as exc:
                    print(w,s);raise
                ncase+=1;ticks+=a;events+=b
            rows.append([n,s,ncase,3,ticks,events]);print(rows[-1],flush=True)
    for n in [6,12,25,50]:
        rng=Random(906+n)
        for i in range(4):
            w=''.join(rng.choice('0123456789ABCDEF') for _ in range(n))
            for s in [1,-1]:sample.append([w,s,5,*run(w,s,5)])
    for name,fields,x in [('controls','word sign turns ticks events',sample),('all','N sign words turns ticks events',rows)]:
        with (out/(name+'.csv')).open('w')as f:
            wr=csv.writer(f,lineterminator='\n');wr.writerow(fields.split());wr.writerows(x)
