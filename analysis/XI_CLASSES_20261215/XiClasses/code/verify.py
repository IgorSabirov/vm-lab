from original import *
from pathlib import Path
import sys, math
from functools import reduce
from operator import and_,or_
D=Path(sys.argv[1])
def rows(name):return csv.DictReader((D/(name+'.csv')).open())
def check(x):
    b=frozenset();seen={};t=0;times={}
    while (x,b) not in seen:
        seen[x,b]=t
        for i in local(x)-b: times[i]=t
        b=b|local(x)
        x=send(x,b);t+=1
    mu=seen[x,b];period=t-mu
    assert mu==max(times.values(),default=-1)+1
    n=len(x[0]); rr=set(); ess=set(); z=x
    for i in range(period):
        rr.update(local(z));ess.update(j for j in b if z[0][j] in (1,2))
        z=send(z,b)
    assert rr<=b and z==x
    if b:
        u=sorted(b);gaps=[j-i for i,j in zip(u,u[1:]+[n+u[0]])]
        assert 4*math.lcm(*gaps)%period==0
    else:assert 2*n%period==0
    return b,min(times.values(),default=-1),mu-1,period,ess,rr,x,t,times
def mask(a):return sum(1<<i for i in a)
def hist(st):
    return dict(tuple(map(int,r.split(':'))) for r in st.split(';'))
def variants(g,e):
    n=len(g);rev=str.maketrans('+-','-+')
    for h in range(n):
        for r in [1,-1]:
            for invert in [0,1]:
                p=[(h+i*r)%n for i in range(n)]
                x=tuple(''.join(s[j] for j in p) for s in (g,e))
                yield tuple(a.translate(rev) for a in x) if invert else x,p
def normal(s):return tuple(tuple(labels.index(a[i:i+2]) for i in range(0,len(a),2)) for a in s)
def compare():
 for n in (3,4):
    total=0;visited=set()
    for row in rows('classes_'+str(n)):
        g,e=row['G'],row['E'];done=set()
        for obs1,p in variants(g,e):
            if obs1 in done:continue
            assert obs1 not in visited
            done.add(obs1);visited.add(obs1)
            events=[(check(x),mask(local(x))) for x in fillings(obs1)]
            def mv(a):return sum(1<<p[i] for i in a)
            total+=len(events);assert len(events)==int(row['size'])
            for k,f in [('mask_hist',lambda t:mv(t[0])),('first_hist',lambda t:t[1]),('last_hist',lambda t:t[2]),('period_hist',lambda t:t[3])]:
                assert Counter(f(t) for t,r in events)==hist(row[k])
            for a,lo,hi,count in [(0,'forced','possible','num_masks'),(4,'forced_essential','possible_essential','num_essential_masks')]:
                m={mv(t[a]) for t,r in events}
                assert len(m)==int(row[count]) and reduce(and_,m)==int(row[lo]) and reduce(or_,m)==int(row[hi])
            assert sum(mask(t[0])==r for t,r in events)==int(row['same_as_first_check'])
            assert sum(t[0]!=t[5] for t,r in events)==int(row['not_all_reappear'])
            assert max(t[7] for t,r in events)==int(row['max_repeat'])
        assert len(done)==int(row['weight'])
    assert total==16**n and len(visited)==9**n
    print('direct per-field and spatial orbits',n,total,len(visited),flush=True)
def scenario(n,Z,choices):
  q=3;g=[];e=[]
  for i in range(n):
    if i in Z:
        z=2 if q else 1
        a,b=dict(O=(z,z),F=(z,3-z),K=(3-z,3-z),W=(3-z,z))[choices.get(i,'F')]
        g.append(a);e.append(b);q=3-q
    else:g.append(q);e.append(q)
  return tuple(g),tuple(e)
def cert():
 tested=0;total=0
 for n in range(3,13):
    for r in rows('stationary_'+str(n)):
        z=[i for i,a in enumerate(r['G']) if a=='0'];anti=len(z)==2 and 2*(z[1]-z[0])==n
        size=int(r['size']);k=int(r['weight']);total+=k
        assert int(r['forced'])==(mask(z) if anti else 0)
        assert int(r['num_masks'])==1 if (not z or (anti and n%4==0)) else int(r['num_masks'])>1
        if anti:
            assert int(r['count_includes_R'])==16 and int(r['count_exact_R'])==(16 if n%4==0 else 13) and int(r['count_exact_field'])==4
        if not z or anti:continue
        for j,v in enumerate(z):
            p=(v-z[j-1])%n;u=z[(j+1)%len(z)];q=(u-v)%n
            choices={v:'O'}
            if p==q:choices[u]='W'
            x=scenario(n,z,choices)
            assert obs(x)[0] in (r['G'],r['G'].translate(str.maketrans('+-','-+')))
            b,_,_,_,_,_,_,_,times=check(x)
            assert v not in b
            expected={i:0 for i in z if i!=v}
            if p!=q:expected[(v-p+q)%n]=2*(p+q)-1
            elif p>1:
                j2=(3*p+1)//2 if p%2 else p//2
                expected[(v-p+j2)%n]=p if p%2 else 3*p-1
            assert times==expected,(n,z,v,times,expected)
            tested+=1
 print('fixed nonzero labelled projections',total,'representative exclusion certificates',tested,flush=True)
 cases=0
 for d in range(2,65):
    n=2*d;z={0,d};target=scenario(n,z,{})
    for u,v in it.product('FWKO',repeat=2):
        prep={0:u,d:v}
        y=scenario(n,z,prep)
        b,_,_,period,ess,rr,final,t,times=check(y)
        expected={}
        for i in z:
            a=prep[i];a2=prep[d-i]
            expected[i]=0 if a in 'FW' else 1 if a=='K' else n-1 if a2 in 'WO' else 2*n-1
            if d%2 and a=='W' and a2 in 'WO':
                for side in [-1,1]:expected[(i+side*((d-1)//2))%n]=d
        assert times==expected,(n,u,v,times,expected)
        assert (final==target and period==1)==(u in 'FK' and v in 'FK')
        assert z<=ess
        assert period==(1 if ('W' not in prep.values() or (d%2==1 and u+v in ['WW','WO','OW'])) else 2*d if u+v=='WW' else 4*d),(d,u,v,period)
        cases+=1
 print('all antipodal tests, 2<=d<=64',cases,flush=True)
def examples():
 for v in [('----++','+--+--'),('-----+','+---+-')]:
    x=normal(v);b,_,_,period,_,_,y,_,_=check(x)
    print('start',v,'B',sorted(b),'d',period)
    for i in range(period):
        r=check(y);print(i,*show(y),*obs(y),sorted(r[0]),r[3],*show(r[6]))
        y=send(y,b)
 for x in fillings(('--+---+','--+-0++')):
    r=check(x);print('n7',show(x),sorted(r[0]),sorted(r[4]),r[3],r[8])
if __name__=='__main__':compare();examples();cert()
