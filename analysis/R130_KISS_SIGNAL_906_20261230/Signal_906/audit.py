from basic import *
import gzip
def metrics():
    joint=read("scan/joint.csv")
    out=[];times=[];stats=[]
    ladder={int(r['d']):r for r in read('data/ladder.csv')}
    old={(r['d'],r['sign'],r['exit']):r for r in read('reference/extended.csv')}
    for s in (-1,1):
        for n in [0]+list(range(2,9)):
            sub=[r for r in joint if int(r['sign'])==s and (not n or int(r['d'])==n)]
            if n:
                for e in ('0','1'):
                    u=old[str(n),str(s),e];sel=[r for r in sub if r['exit']==e]
                    for new,prev in (('phase23','first_hit'),('both','both_hits')):
                        assert sum(int(r['words'])*int(r[new]) for r in sel)==int(u[prev])
                assert sum(int(r['words'])for r in sub if r['H']=='0')==int(ladder[n]['r3'])
            for name in ('R','H0'):
                for target in ('quiet_next','no_exit','phase23','phase46','second23','both'):
                    a=Counter()
                    for r in sub:
                        u={k:int(v)for k,v in r.items() if k!='example'}
                        pred=(u['H']==0)if name=='H0'else (not u['R_conflict'])
                        y={'quiet_next':u['excess']==0,'no_exit':not u['exit']}.get(target,u.get(target))
                        a[('T'if bool(y)==pred else 'F')+('P'if pred else 'N')]+=u['words']
                    tp,fp,fn,tn=[a[k] for k in ('TP','FP','FN','TN')]
                    row=dict(sign=s,d=n or 'all',predictor=name,positive=target,n=tp+fp+fn+tn,predicted=tp+fp,TP=tp,FP=fp,FN=fn,TN=tn,
                             false_discovery=fp/(tp+fp)if tp+fp else '',FPR=fp/(fp+tn) if fp+tn else '')
                    if not n:print(s,name,target,tp,fp,fn,tn)
                    out.append(row)
            a=Counter()
            for r in read('scan/misses.csv'):
                if int(r['sign'])==s and(not n or int(r['d'])==n):a[abs(int(r['first_miss']))]+=int(r['words'])
            assert sum(a.values())==sum(int(r['words'])for r in sub if r['exit']==r['phase23']=='1')
            assert all(24<=u<=27 for u in a)
            times.append(dict(d=n or 'all',sign=s,eligible=sum(a.values()),t24=a[24],t25=a[25],t26=a[26],t27=a[27]))
    save('data/performance.csv',out);save('data/first.csv',times)
def gate(z,s):
    # At the input of the local colour map. Return all central tags in free flight
    # and all whose free update differs from the required contact update.
    u=z if s<0 else D.Q(D.I(z),1)
    free=[];focus=[]
    for m,i,j in u:
        if (i is None)==(j is None):continue
        k=i if i is not None else j
        if k%3!=1:continue
        p=m if i is not None else m>>1;v=(p&1)+2*bool(p&4)
        name=('A' if i!=None else 'B')+str(k)
        free.append(name)
        if v!=(2 if s<0 else 1):focus.append(name)
    return free,focus
def cause():
    failures=[];hist=Counter()
    with gzip.open(BASE/'scan/orbits.csv.gz','rt') as stream:
        next(stream)
        for line in stream:
            w,weight,sign,r,h,x,t,a,b,c,m=line.rstrip().split(',')
            if a!='1' or r!='1':continue
            s=int(sign);z=start(w);base=centre(z)
            for _ in range(23):z=D.step(z,s)[1]
            assert centre(z)==shift(base,23*s)
            for j in range(24,47):
                free,active=gate(z,s)
                z=D.step(z,s)[1]
                wrong=centre(z)!=shift(base,s*j)
                assert wrong==bool(active)
                if wrong:break
            assert j*s==int(m)
            hist[s,j]+=int(weight)
            failures.append(dict(w=w,weight=weight,s=s,exit=t,H=h,onset=s*j,free=' '.join(free),diverging=' '.join(active)))
    print('gate test',len(failures),hist)
    assert sum(hist.values())==7944
    save('data/gate.csv',failures)
    delay=[]
    for n in range(9,41):
        w="7B"+"F"*(n-2)
        z=start(w);c=centre(z);ex=miss=0;hit=0
        for j in range(1,3*n+1):
            z=D.step(z,-1)[1]
            if len(z)!=n*(3 if (-j)%3==2 else 4) and not ex:ex=-j
            if centre(z)!=shift(c,-j) and not miss:miss=-j
            if j==23:hit=int(centre(z)==shift(c,-23))
        assert hit and ex==-3*(n-1) and miss==ex-1
        delay.append(dict(d=n,w=w,phase_minus23=hit,first_exit=ex,first_error=miss))
    save('data/late.csv',delay)
def proofs():
    a=read('growth/summary.csv')
    assert len(a)==6 and len(read('growth/steps.csv'))==sum(int(r['blocks'])for r in a)==14655
    assert sum(int(r['compared_to_source'])for r in a)==179391
    assert len({r['word'] for r in a})==5
    for rr in read('reference/certificates.csv'):
        assert any(all(u[k]==v for k,v in rr.items())for u in a)
    for s in ('1','-1'):
        samples=[u for u in read('local/windows.csv') if u['sign']==s]
        print(s,Counter((u['H'],u['split']) for u in samples))
        assert len(samples)==729
    fam=read('data/sparse.csv')
    counts=Counter()
    for u in fam:
        d=int(u['d']);n=int(u['classes']);counts[d]+=n
        if not int(u['hit_minus23']):continue
        if 0<int(u['exit_magnitude'])<=23:assert 24<=int(u['first_miss_magnitude'])<=27
        r,x=simulate(u['example'],-1)
        assert r['phase23'] and -r['first_after23']==int(u['first_miss_magnitude']) and -r['exit46']==int(u['exit_magnitude'])
    for d in range(9,41):
        assert counts[d]==7*(1+6+36*((d-1)//2)+21*(d%2==0))
    print('sparse',sum(counts.values()),'checked')
if __name__=='__main__':
    if not __debug__:raise ValueError()
    metrics();cause();proofs()
