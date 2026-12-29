"""Certify every pair tail symbolically. Inputs in schedule.csv contain no kappa."""
import csv,json,sys
from pathlib import Path
from collections import Counter,defaultdict
from math import gcd
from fractions import Fraction as F
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base/'engine'))
from affine import Aff,mod,start,tick
from covers import step,parse

def cal_at(a,b,d,v):
    n=len(v)
    def U(i):
        k,j=divmod(i,n);s,t,_=v[j]
        return a+k*b+d*k*(k-1)//2+s+t*k
    return U

def events(state,p,s,t,logs):
    n,x,c=state
    for i in range(p):
        for j in range(p,len(c)):
            ts,es=logs[i,j-p]
            if x[i]==x[j]:
                mask=(c[i]&1)+4*(c[i]//2)+2*(c[j]&1)+8*(c[j]//2)
                z=(t.a,t.b,format(mask,'X'))
                ts.append(z)
                if mask!=(12 if s==1 else 3):es.append(z)
            elif (c[i]==c[j]==(2 if s==1 else 1) and mod(x[i]-x[j],n)==1
                  and all(x[k]!=x[i] for k in range(p,len(c)))
                  and all(x[k]!=x[j] for k in range(p))):
                es.append((t.a,t.b,'84' if s==1 else '12'))

def trace(w,s,a,r,period):
    p,z=start(w,s);q=len(z[1])-p
    def fresh():return {(i,j):([],[]) for i in range(p) for j in range(q)}
    pre=fresh();logs=fresh()
    if period:
        init=y=parse(w)
        for t in range(period):
            u,y=step(y,s)
            for i,(mask,A,B) in enumerate(u):
                nxt,An,Bn=u[(i+1)%len(u)]
                if A!=None and B!=None:
                    ts,es=logs[A,B]
                    e=(t,0,format(mask,'X'))
                    ts.append(e)
                    if mask!=(12 if s>0 else 3):es.append(e)
                if s>0 and (mask,nxt)==(8,4):logs[An,B][1].append((t,0,'84'))
                if s<0 and (mask,nxt)==(1,2):logs[A,Bn][1].append((t,0,'12'))
        assert any(init==y[i:]+y[:i] for i in range(len(y)))
        return pre,logs,0,period,0
    t=0
    while t<a:
        events(z,p,s,Aff(t),pre)
        dt,z,_=tick(z,p,s);t+=dt
    assert a==t
    z0=z
    for i in range(r):
        dt,z,_=tick(z,p,s);t+=dt
    n,x,c=z0;nn,xx,cc=z
    g=nn-n;dx=[v-u for u,v in zip(x,xx)]
    assert g>0 and c==cc
    formal=(Aff(n,g),tuple(Aff(i,j) for i,j in zip(x,dx)),c)
    for i,u in enumerate(formal[1]):
        assert not u<0 and u<formal[0]
        for j in range(i):
            if (j<p)==(i<p):assert not u==formal[1][j]
    dur=Aff(0)
    for i in range(r):
        events(formal,p,s,dur,logs)
        dt,formal,_=tick(formal,p,s);dur+=dt
    assert formal==(Aff(nn,g),tuple(Aff(u,v) for u,v in zip(xx,dx)),c)
    assert dur.a==t-a>0 and dur.b>0
    return pre,logs,g,dur.a,dur.b

def infer(u,m,d):
    # The second differences at lag r are affine in the block index at fixed residue.
    for r in range(1,m+1):
        D=u(2*r)-2*u(r)+u(0)
        if D*m*m!=d*r*r:continue
        if not all(u(i+2*r)-2*u(i+r)+u(i)==D for i in range(2*m)):continue
        rises=[u(i+r+1)-u(i+r)-u(i+1)+u(i) for i in range(r)]
        assert min(rises)>=0 and sum(rises)==D
        return r,D,gcd(*rises)
    raise AssertionError('A valid full-block lag must exist')

def pair(k,a,b,d,g,pre,t,e):
    h=len(e);m=len(t)
    assert h>0 and h*g==d
    truth=F(g*g,d) if d else F(0)
    countT,countE=map(len,pre)
    en=cal_at(a,b,d,e)
    er,ed,ea=infer(en,h,d)
    assert F(ed,er*er)==truth and (F(ea*ea,ed) if ed else 0)==truth
    assert all(en(i+1)>en(i) and en(i+1+h)-en(i+h)-en(i+1)+en(i)==g for i in range(h))
    if not m:
        return [*k,a,g,b,d,h,m,truth,countT,countE,er,ed,ea,'silent']+['']*7
    tn=cal_at(a,b,d,t)
    tr,td,ta=infer(tn,m,d)
    tg=F(ta*ta,td) if td else F(0);ti=F(td,tr*tr)
    if not d:
        assert tg==ti==truth==0
        return [*k,a,g,b,d,h,m,truth,countT,countE,er,ed,ea,'bounded','',tr,td,ta,tg,ti,'']
    # Each T is either an E at the same instant or one tick before its E.
    # Check the event identity as an affine polynomial, even across a block boundary.
    ej={en(i):i for i in range(h+1)}
    marks=[]
    for i,(_,_,mask) in enumerate(t):
        wait=int(mask==('C' if k[2]==1 else '3'))
        j=ej[tn(i)+wait]
        assert en(j+h)==tn(i+m)+wait and tn(i+1)>tn(i)
        marks.append(j)
    turns=[j-i for i,j in zip(marks,marks[1:]+[marks[0]+h])]
    rises=[tn(i+m+1)-tn(i+m)-tn(i+1)+tn(i) for i in range(m)]
    assert min(turns)>=0 and sum(turns)==h and rises==[g*l for l in turns]
    c=gcd(*turns)
    assert c>=1 and h%c==0 and ta*m==tr*g*c
    assert tg==c*c*truth and ti==F(h*h,m*m)*truth
    assert all(tn(i+1)-tn(i)==1 for i,v in enumerate(turns) if not v)
    return [*k,a,g,b,d,h,m,truth,countT,countE,er,ed,ea,'active',c,tr,td,ta,tg,ti,' '.join(map(str,turns))]

def main(dest):
    assert __debug__
    dest.mkdir(parents=True,exist_ok=True)
    header='cohort word sign A B anchor g b d h m kappa pre_T pre_E rE DE aE status c rT DT aT gcd_T index_T turns'.split()
    rows=[];bykind=Counter()
    with (dest/'calendars.jsonl').open('w') as log:
      for group,w,sg,anchor,blocks,period in list(csv.reader((base/'schedule.csv').open()))[1:]:
        s=int(sg);a=int(anchor or 0)
        pre,logs,g,b,d=trace(w,s,a,int(blocks or 0),int(period or 0))
        bykind[group,'sqrt' if d else 'period']+=1
        for (i,j),(t,e) in logs.items():
            k=[group,w,s,i,j]
            row=pair(k,a,b,d,g,pre[i,j],t,e)
            assert len(row)==len(header)
            rows.append(row)
            print(json.dumps(dict(key=k,anchor=a,b=b,d=d,g=g,preT=pre[i,j][0],preE=pre[i,j][1],T=t,E=e),separators=(',',':')),file=log)
    print(bykind)
    assert len(rows)==1098
    with (dest/'tails.csv').open('w')as out:
        o=csv.writer(out,lineterminator='\n');o.writerow(header);o.writerows(rows)
    totals=defaultdict(Counter)
    for row in rows:
        r=dict(zip(header,row));c=totals[r['cohort'],r['sign']]
        c['pairs']+=1;c[r['status']]+=1
        if r['status']=='active':
            c['c'+str(r['c'])]+=1
            c['gcd_exact']+=r['gcd_T']==r['kappa']
            c['index_exact']+=r['index_T']==r['kappa']
            c['equal_estimates_wrong']+=r['gcd_T']==r['index_T'] and r['kappa']!=r['gcd_T']
    print(dict(totals))
    with (dest/'summary.csv').open('w')as out:
        o=csv.writer(out,lineterminator='\n')
        tags='pairs active bounded silent c1 c2 gcd_exact index_exact equal_estimates_wrong'.split()
        assert all(set(x)<=set(tags) for x in totals.values())
        o.writerow(['cohort','sign',*tags])
        for k,x in sorted(totals.items()):o.writerow([*k,*[x[t]for t in tags]])

if __name__=='__main__':main(Path(sys.argv[1]) if len(sys.argv)>1 else base/'out')
