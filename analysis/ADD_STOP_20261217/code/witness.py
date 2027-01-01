"""Named checks of autonomous and one-event branches against the word equations."""
from pathlib import Path
import sys,csv
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'inputs'))
import r130_reference as r
from probe import cyc,cap,vals,cert,decode,step,show
out=Path(sys.argv[1]); eps=(1,-1)
def J(x):
    return bytes(r.word(r.r2(r.named(x))))
def align(x,d):
    return x if d==1 else J(x)
def word(x):
    return bytes(r.word(x))
def move(x,d):
    return r.transport(r.interact(x,eps),2,d<0)
def undo(x,d):
    return r.interact(r.transport(x,2,d>0),eps)
def known(m,j):
    j%=m+1
    if j==0:return decode('0'*m+'69')
    if j==1:return decode('438'+'0'*(m-1))
    return decode('41'+'0'*(j-1)+'28'+'0'*(m-j))
def eq(a,b):return len(a)==len(b) and b in a+a
def mask_interact(x,skip):
    # selective omission at one vertex/pair for the separate control only
    n=len(x);w=word(x)
    assert (w[-1],w[0]) not in [(1,2),(8,4)]
    y=[];i=0
    while i<n:
        a,v=x[i]
        if i+1<n and (v,w[i+1]) in [(1,2),(8,4)] and (('m' if v==1 else 'q') not in skip):
            y.append((r.join(a,x[i+1][0]),v+w[i+1]));i+=2;continue
        if v in [3,12] and ('s' if v==3 else 'p') not in skip:
            l,b=(1,2) if v==3 else (8,4)
            y.extend([(r.left(a),l),(r.right(a),b)])
        else:y.append(x[i])
        i+=1
    return tuple(y)
with (out/'short.csv').open('w') as f:
    tab=csv.writer(f,lineterminator='\n')
    tab.writerow('input ray omitted_at_0 t word S1 M1 S2 M2 C1 C2'.split())
    for seed in ['69','069','096','3c','38844','12c','384','0690f','17c','120','0069','5a00']:
        orig=r.named(decode(seed))
        for d in [1,-1]:
            initial=orig if d==1 else r.interact(orig,eps)
            for skip in (['','sm','pq','sp','mq'] if seed in ['3c','38844'] and d==1 else ['']):
                y=initial
                for t in range(17):
                    w=word(y)
                    tab.writerow([seed,d,skip or '-',t,show(w),*vals(w),*cap(w)])
                    assert cap(w)==cap(word(orig))
                    if seed=='69':
                        assert r.equal(orig,r.interact(r.r2(orig),eps))
                        exp='69' if t==0 else '3c' if t==1 else '1'+'0'*(t-1)+'2c'
                        assert eq(align(w,d),decode(exp))
                    if seed=='069':assert eq(align(w,d),known(1,t))
                    if seed=='096' and t>=3:
                        assert cert(align(w,d)) and vals(align(w,d))==(0,0,1,0)
                    if seed=='38844' and d==1 and t>=1:
                        if skip in ('sp','sm'):
                            assert eq(w,decode('12c'+'0'*(t-1)+'c')) and vals(w)==(0,1,2,0)
                        if not skip:
                            assert eq(w,decode('1'+'0'*t+'2c'+'0'*(t-1)+'c')) and vals(w)==(0,0,2,0)
                    if t==16:break
                    if t==0 and skip:
                        check=step(w,skip)
                        post=mask_interact(y,skip)
                        y=r.transport(post,2)
                        assert eq(word(y),check)
                    else:
                        check=step(align(w,d))
                        y=move(y,d)
                        assert eq(align(word(y),d),check)
                for t in range(16-int(bool(skip))):y=undo(y,d)
                if skip:assert r.equal(r.transport(y,2,True),post)
                else:assert r.equal(y,initial)
with (out/'family.csv').open('w') as f:
    tab=csv.writer(f,lineterminator='\n')
    tab.writerow('ray m L base skipped_I first_reactivation period times_checked acts_returned restored'.split())
    for d in [1,-1]:
        init=r.named(decode('69'))
        x=move(init,d)
        for m in range(2,65):
            x=move(x,d)
            v=align(word(x),d)
            assert eq(v,decode('1'+'0'*(m-1)+'2c')) and vals(v)==(0,0,1,0)
            y=r.transport(x,2,d<0)
            start=word(y)
            p=m+1
            act=[]
            for j in range(2*p+1):
                u=align(word(y),d)
                assert eq(u,known(m,j)) and cap(u)==(1,1)
                a,b,c,e=vals(u)
                if a+b:act.append(j)
                assert a==int(j%p==1) and e==int(j%p==m) and b+c==0
                if j<2*p:y=move(y,d)
            assert act==[1,1+p]
            for j in range(2*p):y=undo(y,d)
            y=r.transport(y,2,d>0)
            assert r.equal(y,x)
            for j in range(m):y=undo(y,d)
            assert r.equal(y,init)
            tab.writerow([d,m,len(x),show(word(x)),show(start),m+2,p,2*p+1,len(act),1])
print('OK: autonomous named witnesses and 126 named pulse histories. No cyclic identification of names.')
