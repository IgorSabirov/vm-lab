"""Explicit finite dynamics and independent static inference from initial bonds."""
from pathlib import Path
import csv,sys,math
from collections import Counter,defaultdict
D=Path(sys.argv[1]);D.mkdir(parents=True,exist_ok=True)
def table(key,head,rows):
    with (D/(key+'.csv')).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(head.split());w.writerows(rows)
def J(s):return s[::-1].translate(str.maketrans('10','01'))
def rots(s):return [s[i:]+s[:i] for i in range(len(s))]
def orbit(s):return min(rots(s))
def strn(x,n):return format(x,'0%db'%n)
def step(x,n):
    a=(x>>1)|((x&1)<<(n-1))
    b=((x<<1)&((1<<n)-1))|(x>>(n-1))
    return (x&a)|(x&b)|(a&b)
def evolve(x,n):
    tr=[];t=-1
    while x not in tr:
        if t<0 and 2*x.bit_count()!=n:t=len(tr)
        tr.append(x);x=step(x,n)
    first=tr.index(x)
    return t,first,len(tr)-first,tr
def from_bonds(s):
    # Pin the equal bonds and fill each intervening arc, no CA updates.
    n=len(s);a=[i for i in range(n) if s[i]==s[(i+1)%n]]
    if not a:return -1,0,2,s,[],[]
    g=Counter();h=Counter();end=list(s);st=0
    for i,j in zip(a,a[1:]+[a[0]+n]):
        d=j-i;st=max(st,(d-1)//2)
        if d%2:(h if s[i]=='1' else g)[d]+=1
        for l in range(1,d+1):
            end[(i+l)%n]=s[i] if 2*l<=d+1 else s[j%n]
    if sum(g.values())!=sum(h.values()):t=0
    elif g==h:t=-1
    else:t=1+min((d-1)//2 for d in g.keys()|h.keys() if g[d]!=h[d])
    return t,st,1,''.join(end),sorted(g.elements()),sorted(h.elements())
size=[];dist=[];previous=[];comparison=[];aggregate=[];examples=[];delays=[]
with open(sys.argv[2]) as f:old={r['word']:r for r in csv.DictReader(f)}
for n in range(1,19):
    cnt=Counter();stable=set();orbits=set();bad=set();fs=Counter();stt=Counter();merget=Counter()
    for x in range(2**n):
        s=strn(x,n)
        t,pre,p,tr=evolve(x,n)
        tt,st,period,f,g,h=from_bonds(s)
        assert (t,pre,p,f)==(tt,st,period,strn(tr[pre],n)),(s,t,pre,p,tt,st,period,f,tr)
        fs[t]+=1
        if n==10:
            o=old[s]; oldtau=-1 if o['tau']=='inf' else int(o['tau'])
            check=(oldtau,int(o['preperiod']),int(o['period']),o['F232'],o['J'])
            assert (t,pre,p,strn(step(x,n),n),J(s))==check
            previous.append([s,t,tt,oldtau,pre,p,f,','.join(map(str,g)),','.join(map(str,h))])
        if t!=-1:continue
        a=J(s);b=J(f);os=orbit(s);oa=orbit(a);of=orbit(f);ob=orbit(b)
        sh=next((k for k,z in enumerate(rots(s)) if z==a),-1)
        tt2=next((j for j,u in enumerate(tr) if J(strn(u,n))==strn(u,n)),-1)
        assert (tt2>=0)==(b==f)
        if a==s:assert tt2==0
        else:assert p==1
        assert (sh!=-1)==(os==oa)
        cnt.update(['A'])
        for k,flag in [('S',a==s),('P',s<a),('M',s<a and f==b),('D',s<a and f!=b),('V',os==oa),('G',of==ob),('H',f==b),('alt',p==2)]:
            cnt[k]+=int(flag)
        orbits.add(os)
        if of!=ob:bad.add(os)
        if p==1:stable.add(f)
        if s<a:merget[tt2]+=1
        stt[(int(s==a),pre,p)]+=1
        if n in (10,12):
            examples.append([n,s,a,int(s==a),sh,pre,p,f,b,tt2,os,oa,of,ob,' '.join(strn(y,n) for y in tr)])
        if n==10 and s<a:
            dist.append([s,a,sh,pre,f,b,tt2,os,of])
    for k,v in sorted(fs.items()):delays.append([n,k,v])
    for k,v in sorted(stt.items()):aggregate.append([n,*k,v])
    tau_max=max(fs)
    upper=max(0,n//4-1) if n%2==0 else 0
    assert tau_max==upper
    j=sum(orbit(J(x))==x for x in orbits)
    size.append([n,2**n]+[cnt[k] for k in ['A','S','P','M','D','V','G','H','alt']]+[len(stable),len(orbits),j,(len(orbits)-j)//2,len(bad)//2,tau_max])
    print(n,'all',cnt['A'],'self',cnt['S'],'pairs',cnt['P'],'merge timings',sorted(merget.items()),'rot-pairs',(len(orbits)-j)//2,'persistent rot',len(bad)//2,flush=True)
table('exhaustive','n tested A S P M D V G H alternating fixed_limits R self_R pairs_R persistent_R max_finite_tau',size)
table('n10_n12','n w Jw self shift preperiod period eventual_w eventual_Jw merge_t orbit J_orbit eventual_orbit J_eventual_orbit trajectory',examples)
table('pairs10','w Jw left_shift_to_Jw stabilization limit Jlimit merge_t orbit limit_orbit',dist)
table('old10','w tau_forward tau_bonds tau_old preperiod period ultimate zero_odd_gaps one_odd_gaps',previous)
table('stabilization','n self preperiod period count',aggregate)
table('delays','n tau count',delays)
