"""One oscillator on two alternatives, exact distinguishability of integer drive words."""
from collections import defaultdict, Counter
import math,cmath,statistics
from functools import lru_cache
from pathlib import Path
import sys,json
from law import Q,L,decode,encode,display,joint,occupancy,read,same,step,traj
import csv
ROOT=Path(sys.argv[1])
# Exact excerpt from JointWrites_906/bridge/Parts_906/src/hybrid.py.
@lru_cache(65536)
def osc(s,ds):
    if not ds:return 0j,0.
    q,h=osc(s,ds[:-1]);r=cmath.exp(-1j*s);f=ds[-1]*.5
    beta=(r-1)*f
    return r*q+beta,h+(s-math.sin(s))*f*f+(beta*(r*q).conjugate()).imag
@lru_cache(65536)
def overlap(s,d,e):
    a,x=osc(s,d);b,y=osc(s,e)
    return cmath.exp(-abs(a-b)**2/2+1j*(y-x+(a.conjugate()*b).imag))
import hashlib
s=Path(__file__).read_text()
fragment=s[s.index('@lru_cache(65536)'):s.index('import hashlib')]
assert hashlib.sha256(fragment.encode()).hexdigest()=='309f7f811ac7fa3b17114d8cfcac1b5857df3b20d8adc3a9ae5a46d7386f099b'
archived=ROOT/'bridge/Parts_906/src/hybrid.py'
if archived.is_file(): assert fragment in archived.read_text()
def fock(q,h):
    z=cmath.exp(-.5*abs(q)**2+1j*h)
    v=[z]
    for n in range(1,192):
        z*=q/math.sqrt(n)
        v.append(z)
    mu=abs(q)**2
    assert mu<192 and abs(z)**2*mu/(192-mu)<1.e-25
    assert abs(sum(abs(x)**2 for x in v)-1)<1.e-12
    return v

def run(q,h,s,drives):
    r=cmath.exp(-1j*s)
    for d in drives:
        f=d/2
        q0=r*q
        b=f*(r-1)
        h+=f*f*(s-math.sin(s))+(b*q0.conjugate()).imag
        q=q0+b
    return q,h

def delta(a,b):
    return tuple(i-j for i,j in zip(a,b,strict=True))

def drive(n,l):
    return delta((n,*l[:-1]),l)


def inputs():
    rows=list(read(ROOT/'synch/witness_pair.csv'))
    rows2=list(read(ROOT/'synch/classify.csv'))
    assert len(rows)==len(rows2)==9972
    for ix,(r,c) in enumerate(zip(rows,rows2,strict=True),start=1):
        assert all(r[k]==c[k] for k in ('start','k','l'))
        x=Q(decode(r['postL']));y=Q(decode(r['alt']))
        assert occupancy(x)==occupancy(y)
        yield ix,r,c,x,y

# Prove separation of final amplitudes by a direct bound on truncated complex
# exponentials. No floating hash, no need to invoke transcendence.
SCALE=1<<150
BIN=1<<90
M=600
F=math.factorial(M)
assert 144**M*SCALE < F
def approx(j):
    a=1;b=0;z=1
    # F times Taylor polynomial through M at i*j, with integer arithmetic.
    for k in range(M-1,-1,-1):
        z*=k+1
        a,b=z-b*j,a*j
    # With a=1 initialized above we included order M as well.
    assert 144**(M+1)*SCALE < F*(M+1)
    return (a*SCALE//F,b*SCALE//F)
exp=[approx(k) for k in range(145)]
assert exp[0]==(SCALE,0)
weights=[(x-a,y-b) for (a,b),(x,y) in zip(exp,exp[1:])]
def trim(word):
    k=0
    while k<len(word) and word[k]==0:k+=1
    return tuple(word[k:])
def certify(words):
    keys=set()
    for word in words:
        x=y=0
        for d,(a,b) in zip(reversed(word),weights):
            x+=d*a;y+=d*b
        eps=4*sum(map(abs,word))
        u,v=((x+BIN//2)//BIN,(y+BIN//2)//BIN)
        assert abs(x-u*BIN)+eps<BIN//2 and abs(y-v*BIN)+eps<BIN//2
        assert (u,v) not in keys
        keys.add((u,v))
    return len(keys)
# Statistics for exactly one experiment per row. A singleton is decodable from
# the signature in that finite table, without claiming physical readout noise.
group_rows=[]
def grouped(frame,collection,scopes):
    words=set()
    for name,get in scopes.items():
        bucket=defaultdict(list)
        for obj in collection:bucket[get(obj)].append(obj)
        for obs in ('E','N','drive','diff','both_drives','E_drive','E_N','E_N0_N'):
            classes=Counter();unique_groups=0
            for key,objects in bucket.items():
                frequencies=Counter()
                for o in objects:frequencies[o[obs]]+=1
                classes.update(frequencies.values())
                if len(frequencies)==len(objects):unique_groups+=1
            single=classes[1]
            group_rows.append([frame,name,obs,len(collection),len(bucket),
                sum(len(h)>1 for h in bucket.values()),unique_groups,
                sum(classes.values()),single,len(collection)-single,max(classes),
                sum(n*(n-1)//2*v for n,v in classes.items())])
    for obj in collection:
        for w in obj['both_drives']+(obj['diff'],):words.add(trim(w))
    return words
def pack(base,alternative,n,clock):
    diff=delta(alternative,base)
    cur=n;N=[]
    for d in alternative:
        cur-=d;N.append(cur)
    return dict(drive=alternative,both_drives=(base,alternative),diff=diff,
                E=clock,N=(n,*N),E_N=(clock,n,*N),E_drive=(clock,alternative),
                E_N0_N=(clock,n,base,alternative))
def fmt(x):return format(x,'.12g')
phases={}; witness=[];distinct={};qdata=[];residuals=Counter()
example=None
for ix,r,c,x,y in inputs():
    w=r['start'];l=int(r['l']);k=int(r['k']);R=int(r['return_step'])
    ex,nx,ax=traj(x);ey,ny,ay=traj(y)
    assert ex==ey and nx!=ny and R in (36,72)
    h=next(j for j in range(72) if ax[j]!=ay[j])
    assert h==int(r['first_I'])
    d0,d1=drive(len(x),nx),drive(len(y),ny)
    assert abs(d0[h]-d1[h])==1
    assert (d0[:R]*(72//R),d1[:R]*(72//R))==(d0,d1)
    if w not in phases:
        E,N,_=traj(Q(decode(w).translate(L)))
        phases[w]=(E,drive(len(w),N))
    e,d=phases[w]
    assert (d+d)[l:l+72]==d0 and (e+e)[l:l+72]==ex
    start_drive=d+d
    alt_drive=start_drive[:l]+(d1+d1)[:144-l]
    g=pack(start_drive,alt_drive,len(w),e+e)
    p=pack(d0,d1,len(x),ex)
    g.update(ix=ix,start=w,orbit=c['orbit'],k=k,l=l,p=p,R=R)
    p.update(ix=ix,start=w,orbit=c['orbit'],k=k,l=l)
    witness.append(g)
    u,v=x,y
    for t in range(h):u=step(u)[0];v=step(v)[0]
    key=joint(u,v)
    u,v=key;assert occupancy(u)==occupancy(v)
    g.update(ref=u,other=v)
    u0=(d0+d0)[h:h+72];v0=(d1+d1)[h:h+72]
    s=pack(u0,v0,len(u),(ex+ex)[h:h+72])
    if key in distinct:assert distinct[key]['both_drives']==(u0,v0)
    else:
        s.update(orbit=c['orbit'],pre=u,other=v,ix=ix)
        distinct[key]=s
    # Vacuum at the cut after the second write. Branch label is external.
    a,b=d0[:R],d1[:R]
    qa,ha=run(0j,0.,-1,a);qb,hb=run(0j,0.,-1,b)
    for branch,q,z in ((a,qa,ha),(b,qb,hb)):
        qref,zref=osc(-1,branch);assert abs(q-qref)+abs(z-zref)<1e-12,(q,qref,z,zref)
        qret,zret=run(q,z,1,branch[::-1])
        residuals['reverse_q']=max(residuals['reverse_q'],abs(qret))
        residuals['reverse_phase']=max(residuals['reverse_phase'],abs(zret))
        assert abs(qret)+abs(zret)<1.e-11
    # rho_01 = <field_1|field_0>/2 includes the branch-dependent phases.
    dist=abs(qb-qa);V=math.exp(-dist*dist/2)
    rho01=V*cmath.exp(1j*(ha-hb+(qb.conjugate()*qa).imag))/2
    assert abs(2*rho01-overlap(-1,b,a))<1e-12
    assert 0<V<1 and (1-V)/2>0
    partial=sum(a*b.conjugate() for a,b in zip(fock(qa,ha),fock(qb,hb)))/2
    residuals['trace_Fock']=max(residuals['trace_Fock'],abs(partial-rho01))
    assert abs(partial-rho01)<1.e-12
    qdata.append((ix,R,h,dist,V,rho01.real,rho01.imag,math.sqrt(1-V*V),(1+V*V)/2))
    if ix==1:example=dict(start=w,writes=[k,l],R=R,d0=a,d1=b,E=list(ex[:R]),
                rho01=[rho01.real,rho01.imag],D=dist,V=V)
assert len(distinct)==2508
assert {joint(decode(r['preI']),decode(r['other'])) for r in read(ROOT/'allcol/actual_paths.csv') if r['minimum']=='2'}==set(distinct)
scopes={'none':lambda r:0,'orbit':lambda r:r['orbit'],'start':lambda r:r['start'],
        'start_k':lambda r:(r['start'],r['k']),'start_l':lambda r:(r['start'],r['l'])}
# Count collisions among histories from the same labelled preparation.
shared=defaultdict(list)
for row in witness:
    shared[row['start'],row['drive']].append(row)
coll=Counter()
for lists in shared.values():
    if len(lists)<2:continue
    assert len(lists)==2
    a,b=lists
    coll['pairs']+=1
    coll['same_times']+=((a['k'],a['l'])==(b['k'],b['l']))
    coll['same_joint_class']+=((a['ref'],a['other'])==(b['ref'],b['other']))
    coll['symmetric_start']+=(a['start'][:12]==a['start'][12:])
    coll['different_trajectories_after_quotient']+=((a['ref'],a['other'])!=(b['ref'],b['other']))
example['known_start_collision_summary']=dict(coll)
words=grouped('start144',witness,scopes)
words.update(grouped('postL72',[r['p'] for r in witness],scopes))
words.update(grouped('preI72',list(distinct.values()),
    {'none':lambda r:0,'orbit':lambda r:r['orbit'],'ref':lambda r:r['pre']}))
# Each individual endpoint may be evaluated at its own certified return.
words.update(trim(r['p']['drive'][:R]) for r,(_,R,*_) in zip(witness,qdata))
words.update(trim(r['p']['diff'][:R]) for r,(_,R,*_) in zip(witness,qdata))
# Results at each pair's own return time. The vacuum is at post-L.
for frame,rows_out in [('return',witness)]:
    for label,fun in [('none',lambda r:0),('start',lambda r:r['start']),('R',lambda r:r['R'])]:
        for obs in ('drive','diff','both_drives'):
            signatures=defaultdict(Counter)
            for row in rows_out:
                R=row['R']
                if obs=='both_drives':val=tuple(trim(w[:R]) for w in row['p'][obs]);words.update(val)
                else:val=trim(row['p'][obs][:R]);words.add(val)
                signatures[fun(row)][val]+=1
            cls=Counter(n for vals in signatures.values() for n in vals.values())
            totals=[sum(v.values()) for v in signatures.values()]
            group_rows.append([frame,label,obs,len(rows_out),len(signatures),sum(t>1 for t in totals),
              sum(len(v)==sum(v.values()) for v in signatures.values()),sum(cls.values()),
              cls[1],len(rows_out)-cls[1],max(cls),sum(n*(n-1)//2*v for n,v in cls.items())])
separated=certify(words)
with open('injection.csv','w') as f:
    t=csv.writer(f,lineterminator='\n')
    t.writerow('origin condition observation inputs groups nonsingle_groups injective_groups classes singleton_rows ambiguous_rows max_multiplicity colliding_pairs'.split())
    t.writerows(group_rows)
# Counterexample to a field-only decoder between genuinely different states.
def collision(collection,condition,obs):
    index={}
    for o in collection:
        key=condition(o),o[obs]
        if key in index:
            a=index[key]
            if o['other']!=a['other'] and not same(o['other'],a['other']):
                return dict(rows=[a['ix'],o['ix']],pre=[encode(a['pre']),encode(o['pre'])],
                  other=[encode(a['other']),encode(o['other'])],obs=obs,words=o[obs],
                  I0=[display(step(a['other'])[2]),display(step(o['other'])[2])])
        else:index[key]=o
example['collisions']={sc+'_'+obs:collision(list(distinct.values()),f,obs)
          for sc,f in [('ref',lambda x:x['pre']),('global',lambda x:0)]
          for obs in ('drive','diff','both_drives')}
Path('example.json').write_text(json.dumps(example,sort_keys=True,ensure_ascii=False)+'\n')
summary=dict(count=len(witness),preI=len(distinct),separated_polynomials=separated,
             first_visibility=math.exp(-.5*math.sin(.5)**2),
             residuals={k:float(fmt(v)) for k,v in residuals.items()})
for j,k in [(3,'distance'),(4,'visibility'),(7,'distinguishability'),(8,'purity')]:
    a=[t[j] for t in qdata]
    summary[k]=list(map(float,map(fmt,(min(a),statistics.median(a),max(a)))))
print(json.dumps(summary,indent=2,sort_keys=True))
