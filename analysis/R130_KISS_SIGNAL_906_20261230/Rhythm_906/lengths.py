"""Verify first alert without a time channel. Check the observation horizon."""
from sector import *
from local.detector import frame,signal
def audit():
    rr=[];summary=[];witness=[]
    for d in range(2,5):
        nstable=0;exits=0;last=0
        for w in map(''.join,itertools.product('679BDEF',repeat=d)):
            z0=start(w);member=sector([m for m,a,b in z0])>=0
            cols=center(z0);a,b=cols[:d],cols[d:]
            nticks=[]
            for s in (-1,1):
                z=z0;alerts=[]
                for h in range(3*d+1):
                    advance=signal(frame(z))
                    if advance:alerts.append((s*h,advance))
                    if len(z)>4*d:break
                    z=D.step(z,s)[1]
                if member:assert not alerts and h==3*d
                else:
                    expected=h-(3 if s>0 else 2)
                    assert alerts[0]==(s*expected,len(z)-4*d)
                    nticks.append(h)
                rr.append(dict(d=d,w=w,s=s,in_sector=int(member),alarm=alerts[0][0]if alerts else 0,
                               magnitude=alerts[0][1]if alerts else 0,exit=s*h if not member else 0))
            if member:nstable+=1
            else:exits+=1;last=max(last,min(nticks))
        assert last==3*d//2
        summary.append(dict(d=d,stable=nstable,exit=exits,last_visible_at_radius=last))
    for d in list(range(2,33))+[50,63,64]:
        k=d//2
        word='7'+'F'*(k-1)+'B'+'F'*(d-1-k)
        times=[]
        for s in [-1,1]:
            z=start(word)
            for h in range(1,3*d+1):
                z=D.step(z,s)[1]
                if len(z)!=d*(3 if s*h%3==2 else 4):break
            times.append(s*h)
        assert min(map(abs,times))==3*d//2
        witness.append(dict(d=d,k=k,w=word,negative=times[0],positive=times[1],r=3*d//2))
    save('alerts',rr);save('radius',summary);save('sharp',witness)
    print(summary)
if __name__=='__main__':audit()
