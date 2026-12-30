"""Check every provisional colour table. Direct I stages, affine induction, independent E recursion."""
from aliases import *
import induct
import clock
from induct import Aff,mod,tick
induct.setlaw('G')
assert __debug__
def canon(z):
    k=next(i for i,(_,a,b) in enumerate(z) if a==0)
    return tuple(z[k:]+z[:k])
def write(n,heads,data):
    with open('out/'+n+'.csv','w') as f:
        c=csv.writer(f,lineterminator='\n');c.writerow(heads.split());c.writerows(data)
def dense_data(w,s,h):
    z=dense.parse(w); E=[]; I=[];period=0;orig=canon(z)
    for t in range(h):
        y,v=dense.step(z,s)
        assert canon(dense.step(v,-s)[1])==canon(z)
        for i,j,*_ in marks(y,s):
            m=next((m for m,a,b in y if (a,b)==(i,j)),3 if s<0 else 12)
            a,b=verify.decode(m)
            E.append((t,i,j,a,b))
        for k,(m,i,j)in enumerate(y):
            v2,i2,j2=y[(k+1)%len(y)]
            if m in (3,12): I.append((t,i,j,'3' if m==3 else 'C'))
            if (m,v2)==(1,2): I.append((t,i,j2,'12'))
            if (m,v2)==(8,4): I.append((t,i2,j,'84'))
        if not period and canon(v)==orig:period=t+1
        z=v
    return E,sorted(I),period,len(z)
def coded(table):
    return ''.join(format(4*x+y,'X')for (i,j),(x,y)in sorted(table.items()))
def firstlast(E,first=False):
    d={}
    for t,i,j,x,y in E:
        if not first or (i,j)not in d:d[i,j]=x,y
    return d
def isfull(d):
    return len(d)==9 and all(len({d[i,j][0]for j in range(3)})==len({d[j,i][1]for j in range(3)})==3 for i in range(3))
def instantaneous(z,s):
    n,X,C=z;E=[];I=[]
    for i in range(3):
        for u in range(3,6):
            j=u-3;a,b=C[i],C[u]
            if X[i]==X[u]:
                if a==b and a!=3:I.append((i,j,'3'if a==1 else 'C'))
                if not a==b==(2 if s>0 else 1): E.append((i,j,a,b))
            elif a==b and a!=3:
                l,r=(i,u)if a==(1 if s>0 else 2)else (u,i)
                if mod(X[r]-X[l],n)==1 and X[i]not in X[3:] and X[u]not in X[:3]:
                    I.append((i,j,'12'if a==1 else '84'))
                    if a==(2 if s>0 else 1):E.append((i,j,a,b))
    return E,I
def body(r):
    s=r['sign'];n,x,c=r['state'];A=r['anchor'];g=r['delta_L'];dx=r['delta_x']
    def family(a):return Aff(n+a*g,g),tuple(Aff(i+a*v,v)for i,v in zip(x,dx)),c
    f=family(0);t=Aff(A);E=[];I=[]
    for _ in range(r['period_blocks']):
        es,act=instantaneous(f,s)
        E.extend((t.a,t.b,*e)for e in es);I.extend((t.a,t.b,*e)for e in act)
        u,f,counts=tick(f,3,s)
        assert sum(counts)==len(act)
        t+=u
    assert f==family(1) and t==Aff(A+r['duration0'],r['duration_slope'])
    assert all(v==r['passages_per_pair'] for v in Counter((i,j)for t,b,i,j,x,y in E).values())
    return E,I
def at(r,B,k):
    return [(a+b*k+k*r['duration0']+r['duration_slope']*k*(k-1)//2,*args) for a,b,*args in B]
def checkclock(w,s,T,E):
    independent=[]
    for b in clock.forecast(w,s,T+1):
        if min(r[0].t for r in b.values())>=T:break
        for (i,j),(e,*_) in b.items():
            if e.t<T:independent.append((e.t,i,j,clock.color(e.a),clock.color(e.b)))
    assert sorted(independent)==E,(w,s)
def verifylist(E,s):
    for q in range(6):
        stream=[(t,j,x)if i==q else(t,i,y)for t,i,j,x,y in E if q in(i,j+3)]
        for (t,u,x),(v,w,y) in zip(stream,stream[1:]):
            assert (w-u)%3==(-s if q<3 else s)%3
            assert ((x+s-1)%3+1 if (v-t)%2 else 4-x)==y
def allcandidates():
    summary=Counter();periodic=[];rays=[];form=[];nm=0;extra=[];skipped=[]
    early={(q['word'],q['sign']):q for q in csv.DictReader(open('out/locks.csv'))}
    late={(q['word'],q['sign']):q for q in csv.DictReader(open('out/targets.csv'))}
    assert early.keys()<=late.keys() and all(q['six']=='1' for q in late.values())
    for key,r2 in late.items():
        if key in early:
            r=early[key]
            assert r['last_colours']==r2['colour_table']
        else:
            r=dict(r2,first_colours=r2['first_table'],last_colours=r2['colour_table'])
        w,s=r['word'],int(r['sign'])
        E,I,p,L=dense_data(w,s,128 if key in early else 320)
        if key in early:
            assert (len(E),L)==(int(r['events']),int(r['L_at128']))
            assert sum(1<<(3*i+j)for i,j in {(i,j)for t,i,j,x in I if t>=64})==int(r['late_actors'])
        else:
            assert L==int(r['L'])
            r['first_latin']=str(int(isfull(firstlast(E,True))))
        assert coded(firstlast(E,True))==r['first_colours']and coded(firstlast(E))==r['last_colours']
        assert isfull(firstlast(E,True))==int(r['first_latin']) and isfull(firstlast(E))
        verifylist(E,s)
        if p:
            assert r['last_change']=='-1'
            periodic.append([w,s,p]);summary[s,'period']+=1
            continue
        cert=induct.find(w,s,1000)
        if 'period_blocks' not in cert:skipped.append([w,s]);continue
        A=cert['anchor'];T=cert['duration0'];V=cert['duration_slope'];g=cert['delta_L']
        B,C=body(cert);Tmax=A+T*2+V
        E,I,p,_=dense_data(w,s,Tmax)
        checkclock(w,s,Tmax,E);nm+=len(E)
        assert [u for u in E if u[0]>=A]==at(cert,B,0)+at(cert,B,1)
        assert [u for u in I if u[0]>=A]==at(cert,C,0)+at(cert,C,1)
        verifylist(E,s)
        d=firstlast(at(cert,B,0))
        if not isfull(d) or any(d[i,j]!=(x,y)for a,b,i,j,x,y in B):extra.append([w,s]);continue
        assert V>0 and g>0
        bad=[t for t,i,j,x,y in E if d[i,j]!=(x,y)]
        start=max(bad,default=-1)+1
        if key in early: assert (not bad)==bool(int(r['first_latin']))
        assert coded(d)==r['last_colours']
        subset={(i,j) for a,b,i,j,m in C}
        assert len(subset)==len(set(i for i,j in subset))==len(set(j for i,j in subset))==3
        assert len({(i+j)%3 for i,j in subset})==1
        assert all((i,j)in subset for i,j in d if d[i,j] in ((1,1),(2,2)))
        assert all((x+j-d[i,0][0])%3==(y-i-d[0,j][1])%3==0 for (i,j),(x,y)in d.items())
        which=lambda mask:' '.join(str(i)+str(j)for a,b,i,j,m in C if m==mask)
        no3=int(all(3 not in verify.decode(int(m,16))for m in w))
        rays.append([w,s,int(not bad),start,no3,coded(d),A,cert['period_blocks'],T,V,g,cert['kappa'],cert['passages_per_pair'],*[which(m)for m in ('3','C','12','84')]])
        summary[s,cert['kappa'],bool(bad),no3]+=1
        for X,ch in [(B,'E'),(C,'I')]:
            for a,b,i,j,*m in X:form.append([w,s,a,b,str(i)+str(j),ch,''.join(map(str,m))])
    print(summary,'verified',nm,'via clock; unknown',len(skipped),'reject',len(extra),skipped[:4],extra[:4])
    write('bounded','word sign period',periodic)
    write('rays','word sign initial valid_from no3 table anchor steps duration slope g kappa h split3 splitC merge12 merge84',rays)
    write('affine','word sign t0 slope pair type colours_or_mask',form)
    write('unproved','word sign',skipped)
    write('rejected','word sign',extra)
if __name__=='__main__':allcandidates()
