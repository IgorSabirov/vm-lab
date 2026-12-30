"""Phase-by-phase audit. No placement variable enters the physical update."""
from collections import defaultdict,Counter
from itertools import product
from pathlib import Path
import sys,csv
HERE=Path(__file__).resolve().parent
SOURCE=HERE.parent if (HERE.parent/'src/confirm.py').exists() else HERE.parent/'Roles_906'
sys.path.insert(0,str(SOURCE/'src'))
from confirm import induct,body,clock,dense,verify,canon,marks,at
assert __debug__
def table(name,fields,data):
    with (HERE/(name+'.csv')).open('w',encoding='utf8',newline='') as f:
        csv.writer(f,lineterminator='\n').writerows([fields.split(),*data])

def maximum(options):
    # Matching columns are timestamps, even for several simultaneous passages.
    used={}
    def tryadd(left,visited):
        for key in sorted(options[left]):
            if key in visited:continue
            visited.add(key)
            if key not in used or tryadd(used[key],visited):
                used[key]=left;return True
        return False
    return sum(tryadd(i,set())for i in range(len(options)))

def delay(r,E,I):
    # An event in block k+v, relative to the origin of block k.
    T=r['duration0'];g=r['duration_slope'];a=r['anchor']
    def shift(e,v):
        t,h=e
        return (t+h*v+v*T+g*v*(v-1)//2,h+v*g)
    events={p for p in E if E[p]}
    copies={shift(p,v)for v in [-1,0,1] for p in events}
    delta=Counter();free=[];actual=[];forward=[]
    for p in sorted(I):
        t,h=p
        if sum(1 if len(m)==1 else -1 for i,j,m in I[p])<=0:continue
        forward.append(p)
        delta.update({w-t for w,k in copies if k==h})
        free.append({(t,h),(t+1,h)}&copies)
        actual.append({(t+(m=='C'),h)for i,j,m in I[p] if len(m)==1})
        assert actual[-1] and actual[-1]<=free[-1]
    # Demand graph for delays 0,1 has no path through the seam.
    assert (a,0) not in forward or (a+T-1,g) not in forward
    best=max(delta.values())
    assert best<len(forward)
    tied=' '.join(str(k)for k in sorted(delta)if delta[k]==best)
    m=maximum(free);n=maximum(actual)
    assert n<=m
    return [best,tied,m,n]

def certify_echo(r,E,I):
    A=r['anchor'];N=r['duration0'];g=r['duration_slope'];s=r['sign']
    def later(seq):
        out=set()
        for t,h,i,j in seq:
            if t+1>=A+N and h==g:
                assert t+1==A+N;out.add((A,0,i,j))
            else:out.add((t+1,h,i,j))
        return out
    bycolour=lambda c:{(t,h,i,j) for (t,h),line in E.items()for i,j,x,y in line if x==y==c}
    byop=lambda code:{(t,h,i,j) for (t,h),line in I.items()for i,j,m in line if m==code}
    gates=['3','C','12','84']if s==1 else['12','84','3','C']
    assert byop(gates[0])==bycolour(1) and byop(gates[3])==bycolour(2)
    if s>0:assert later(byop('C'))==bycolour(3)
    else:assert byop('84')<=later(bycolour(3))
    true_count=len(byop(gates[1]))
    return [true_count,len(bycolour(3))-true_count]

def audit(w,s,orbit):
    r=induct.find(w,s,3000);e0,i0=body(r);E=defaultdict(list);I=defaultdict(list)
    for t,h,*data in e0:E[t,h].append(tuple(data))
    for t,h,*data in i0:I[t,h].append(tuple(data))
    echo=certify_echo(r,E,I)
    stat=Counter();events=[];fixed=set(product(range(3),repeat=3))
    for t,h in sorted(E.keys()|I.keys()):
        e=E[t,h];iop=I[t,h]
        assert len({i for i,j,x,y in e})==len(e)
        d=sum(s*(1 if len(m)==1 else -1)for i,j,m in iop)
        P=d>0;Y={i for i,j,x,y in e if x>=2 and y%2}
        obs={i:(j,x)for i,j,x,y in e};ok=set();split=code=0
        for i,u,j in product(range(3),repeat=3):
            active=i in obs; pulse=active and obs[i][0]==j
            apart=(P+(u in Y)+pulse==active)
            col=not active or (d,int(u in Y))==clock.code(obs[i][1])
            split+=apart;code+=col
            if apart and col:ok.add((i,u,j))
        fixed.intersection_update(ok)
        stat['times']+=1;stat['positive']+=P;stat['negative']+=d<0
        stat['over']+=d>1;stat['positive_empty']+=P and not e
        stat['negative_empty']+=d<0 and not e
        stat['triple_negative']+=d<0 and len(e)==3
        stat['no_split']+=not split;stat['no_code']+=not code;stat['no_both']+=not ok
        if P and not e:assert s==1 and any(m=='C' for i,j,m in iop)
        if s>0 and P:assert any(m=='C' or m=='3' for i,j,m in iop)
        if not orbit or not ok:events.append([w,s,t,h,d,
            ' '.join(f'{i}{j}={m}'for i,j,m in iop),' '.join(f'{i}{j}={x}{y}'for i,j,x,y in e),
            ''.join(map(str,sorted(Y))),split,code,len(ok)])
    assert stat['no_split']==stat['positive_empty']
    if s>0:
        assert stat['positive_empty']>0
        fit=delay(r,E,I)
    else:
        fit=['']*4
        if r['kappa']=='2':assert len(fixed)==1 and not stat['no_both']
        else:assert r['kappa']=='6' and stat['positive']==0 and stat['negative_empty']==3
    if not orbit:direct(r,e0,i0)
    return [w,s,orbit,r['kappa'],r['anchor'],r['duration0'],r['duration_slope'],
        *(stat[z]for z in keys),len(fixed),*echo,*fit],events

def txt(z):return ''.join('%X'%m for m,*_ in z)
def direct(r,e0,i0):
    # Replay all I,Q,L transitions of the first two repetitions, both signs.
    w=r['word'];s=r['sign'];a=r['anchor'];T=a+2*r['duration0']+r['duration_slope']
    z=dense.parse(w);ev=[];operations=[]
    for j in range(T):
        if s>0:before=z;post=dense.I(before);q=dense.Q(post,1);new=dense.L(q,1)
        else:q=dense.L(z,-1);before=dense.Q(q,-1);post=dense.I(before);new=post
        assert canon(dense.step(new,-s)[1])==canon(z)
        if j>=a:
            joint={(i,l):m for m,i,l in before if i!=None and l!=None}
            for i,l,*_ in marks(before,s):
                x,y=verify.decode(joint.get((i,l),12 if s>0 else 3))
                ev.append((j,i,l,x,y))
            for k,(m,i,l)in enumerate(before):
                t,u,v=before[(k+1)%len(before)]
                if m in (3,12): operations.append((j,i,l,'%X'%m))
                if (m,t)==(1,2): operations.append((j,i,v,'12'))
                if (m,t)==(8,4): operations.append((j,u,l,'84'))
            if j<a+r['duration0'] and (s*(len(new)-len(z))!=0 or marks(before,s) or j in (148,)):
                steps.append((w,s,j,s*(len(new)-len(z)),txt(z),txt(q),txt(before),txt(post),txt(new)))
        z=new
    for raw,real in ((e0,ev),(i0,operations)):
        assert sorted(real)==sorted(at(r,raw,0)+at(r,raw,1))

keys='times positive negative over positive_empty negative_empty triple_negative no_split no_code no_both'.split()
steps=[];output=[];bad=[]
if __name__=='__main__':
    with (SOURCE/'inputs/orbits.csv').open(encoding='utf8') as f:
        orbits=list(csv.DictReader(f))
    assert len(orbits)==25
    for entry in [dict(representative=w,last_cut='') for w in ('7BC','46980')]+orbits:
        for sign in (1,-1):
            row,events=audit(entry['representative'],sign,entry['last_cut'])
            output.append(row);bad.extend(events)
            if entry['last_cut']:assert row[3]==entry['k_plus' if sign==1 else 'k_minus']
            else:print(row)
    print('tiers',Counter((r[1],r[3],r[-2]==r[8])for r in output[4:]))
    table('summary','word sign cut kappa anchor T slope '+' '.join(keys)+' fixed echo indirect_33 best_offset_count offsets max_either max_own',output)
    table('witness','word sign t slope D actions passages Y_lines partition_options code_options both_options',bad)
    table('native','word sign j D start Q_output_or_Linverse_output before_I after_I finish',steps)
