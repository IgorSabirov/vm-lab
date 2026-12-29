"""R130. Query each potential merge, observable geometry, opposite displacements.
Usage: python3 -B gap_goal/run.py Triple_906 OUTPUTDIR
"""
from pathlib import Path
from collections import Counter,defaultdict
from itertools import product,combinations
import sys,csv,io,gzip
assert __debug__
root=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
sys.path.insert(0,str(root/'base/code'))
import core as C
import r130_reference as R
eps=1,-1
inputs=list(csv.DictReader(open(root/'base/inputs/data/unmarked.csv')))
assert len(inputs)==19798
def save(name,cols,rows):
    with open(out/(name+'.csv'),'w',newline='')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(cols.split());w.writerows(rows)
def fmt(w):return ''.join('0123456789ABCDEF'[k]for k in w)
def writer(name,fields):
    o=io.TextIOWrapper(gzip.GzipFile(str(out/(name+'.csv.gz')),'wb',mtime=0),newline='')
    w=csv.writer(o,lineterminator='\n');w.writerow(fields.split());return w,o
def step(w,d):return C.stream(C.interact(w),d)
def first(w,d):return C.stream(w,-1)if d==-1 else w
def orient(x):return 1 if x in (1,8)else -1
def lane(x):return 5 if x in(1,4)else 10
def advance(w,i,l,h,neutral=False):
    for j in range(1,len(w)+1):
        z=w[(i+j*h)%len(w)]&l
        if z==l or z and not neutral:return j
    return 0
def gap(w,i,l,x):
    h=orient(x)
    g=advance(w,i,l,h)
    y=w[(i+g*h)%len(w)]&l
    n=advance(w,i,l,h,True)
    N=n+advance(w,i,l,-h,True)if n else 0
    return g,y,n,N
def at(v,i):
    return any(n==('v',('atom',i),('atom',(i+1)%len(v)))for n,j in R.interact(R.named(v),eps))
def candidates(z):
    n=len(z)
    for i,b in enumerate(z):
        j=(i+1)%n;p=z[j]
        if b&5==1 and p&10==2:yield i,'12',gap(z,i,5,1),gap(z,j,10,2)
        if b&10==8 and p&5==4:yield i,'84',gap(z,j,5,4),gap(z,i,10,8)
def census():
    records=Counter();checks=Counter();ex={};trials=0
    w,f=writer('all_attempts','ring direction step before edge pair gA nearestA neutralA arcA gB nearestB neutralB arcB merge')
    for r in inputs:
        for d in (1,-1):
            z=first(C.read(r['ring']),d)
            for t in range(8):
                trials+=1;v=C.interact(z);n=len(z)
                scan=list(candidates(z))
                done=0
                if scan:
                    refs=R.interact(R.named(z),eps)
                    act={name[1][1] for name,c in refs if name[0]=='v'}
                    label=fmt(z)
                    assert C.cyclic(v)==C.cyclic(R.word(refs))
                    for i,typ,a,b in scan:
                        m=int(i in act);done+=m
                        assert m==int(a[0]>1 and b[0]>1)
                        key=(d,typ,*a,*b)
                        row=(r['ring'],d,t,label,i,typ,*a,*b,m)
                        records[(*key,m)]+=1;w.writerow(row)
                        ex.setdefault((*key,m),row)
                        checks[d,typ, int(a[0]==1),int(b[0]==1),m]+=1
                    assert done==len(act)
                assert len(v)==n+z.count(3)+z.count(12)-done
                z=C.stream(v,d)
                if t==2 and d>0:assert fmt(C.cyclic(z))==r['forward']
                if t==2 and d<0:assert fmt(C.cyclic(v))==r['backward']
    f.close();assert trials==316768
    # Enumerate all threshold splits on observed gaps. No value singled out at input.
    save('pairs','direction pair blockedA blockedB merged records',[(*k,v)for k,v in sorted(checks.items())])
    print('transitions, attempts, merges',trials,sum(records.values()),sum(v for k,v in records.items()if k[-1]),checks,flush=True)
    blocks=Counter()
    for key,num in records.items():
        d,k,a,x,na,da,b,y,nb,db,status=key
        F=lambda g,z:('free' if g>1 else ('neutral'if z in (5,10)else 'active'))
        blocks[d,F(a,x),F(b,y),status]+=num
    save('blocks','direction A B merged count',[(*k,v)for k,v in sorted(blocks.items())])
    test=[];views=[];examples=[]
    for side in (-1,0,1):
        rows={k:v for k,v in records.items()if side==0 or k[0]==side}
        for name,keys in [('gA',(2,)),('gB',(6,)),('min_g',()),('both',(2,6)),('arc',(5,9)),('neutral',(4,8)),('neutral_arc_pair',(1,4,5,8,9)),('with_both_neutrals',(1,4,5,8,9)),('full_neutral_gap',(1,2,4,5,6,8,9))]:
            h=defaultdict(Counter);eg={}
            for k,v in rows.items():
                if name=='with_both_neutrals' and (not k[4]or not k[8]):continue
                q=tuple(k[i]for i in keys)if keys else (min(k[2],k[6]),)
                h[q][k[-1]]+=v;eg.setdefault((q,k[-1]),ex[k])
            mixed=[b for b,z in h.items()if len(z)==2]
            views.append((side,name,len(h),len(mixed),sum(sum(h[b].values())for b in mixed),sum(min(h[b].values())for b in mixed)))
            if mixed:
                q=max(mixed,key=lambda b:(sum(bool(x) for x in b),min(h[b].values())))
                for m in (0,1):examples.append((side,name,*eg[q,m]))
        for name in ('A','B','min'):
            hist=Counter()
            for k,v in rows.items():
                x={'A':k[2],'B':k[6],'min':min(k[2],k[6])}[name];hist[x,k[-1]]+=v
            for k in range(1,max(u for u,z in hist)+2):
                for sign in (1,-1):
                    err=sum(num for (x,m),num in hist.items()if int((x>=k)^(sign<0))!=m)
                    test.append((side,name,k,sign,err))
    save('views','direction view values mixed_values ambiguous_attempts minimum_errors',views)
    save('counterexamples','view_direction view ring direction step before edge pair gA nearestA neutralA arcA gB nearestB neutralB arcB merge',examples)
    save('thresholds','direction feature cutoff polarity errors',test)
    print('rules exact',[row for row in test if row[-1]==0],flush=True)

def tracked(w,i,y,k,sg,limit=8,position=False):
    x=w[i]&k;h=orient(x)
    dist=[];events=[];words=[]
    for it in range(limit+1):
        n=len(w);g=(h*(y-i))%n
        assert w[i]&k==x and w[y]&k==k and 0<g<n
        dist.append(g);words.append(w)
        if it==limit:break
        z=[];mI=mY=None
        for j,a in enumerate(w):
            if j==y:mY=len(z)
            if (w[j-1],a)in ((1,2),(8,4)):
                if j==i:mI=len(z)-1
                continue
            b=w[(j+1)%n]
            if j==i:mI=len(z)+int(a in (3,12) and h==-1)
            if (a,b)in ((1,2),(8,4)):z.append(a+b)
            elif a==3:z.extend([1,2])
            elif a==12:z.extend([8,4])
            else:z.append(a)
        e=1 if w[i]in(3,12)else -int((w[i-1],w[i])in ((1,2),(8,4))or(w[i],w[(i+1)%n])in((1,2),(8,4)))
        shift=-sg if k==5 else 0
        i=(mI+shift)%len(z);y=(mY+shift)%len(z)
        w=C.stream(tuple(z),sg)
        assert (h*(y-i))%len(w)==g+e
        events.append(e)
    if position:return i,y,words[-1]
    return dist,events,words
def kicks():
    count=Counter();examples={};fixed=[];catalog=[]
    for r in inputs:
        for sg in (1,-1):
            w=first(C.read(r['ring']),sg);n=len(w)
            for i,a in enumerate(w):
                for k in (5,10):
                    x=a&k
                    if x in (0,k):continue
                    h=orient(x);d,y,nd,D=gap(w,i,k,x)
                    if y!=k:continue
                    j=(i+h*d)%n
                    if d<2 or w[(j+h)%n]&k:continue
                    count[sg,'test']+=1
                    cases=[]
                    for move in (-1,0,1):
                        p=(j+h*move)%n
                        z=list(w);z[j]^=k;z[p]|=k
                        g,ev,words=tracked(tuple(z),i,p,k,sg)
                        assert g[0]==d+move
                        cases.append((g,ev,words))
                    g0=cases[1][0]
                    G=[u[0]for u in cases]
                    def text(g):return '.'.join(map(str,g))
                    cat=[r['ring'],sg,i,x,j,d,*map(text,G)]
                    catalog.append(cat)
                    for pos,side in ((0,'minus'),(2,'plus')):
                        g=G[pos]
                        hits=[t for t in range(1,9)if g[t]==g0[t]]
                        if hits:
                            count[sg,'same_once_'+side]+=1
                            if hits[-1]==8:count[sg,'end_'+side]+=1
                    unison=[t for t in range(1,9)if G[0][t]==g0[t]==G[2][t]]
                    same=[t for t in range(1,9)if G[0][t]==g0[t]==G[2][t]==d]
                    stable=len(set(g0))==1
                    for desc,yes in [('nominal_stable',stable),('both_ever',bool(unison)),('both_end',8 in unison),('both_return',bool(same)),('both_stable',bool(same)and stable),('both_stationary_suffix',7 in same and 8 in same),('both_separate',all(any(u[t]==g0[t]for t in range(1,9))for u in (G[0],G[2]))),('both_separate_stable',stable and all(any(u[t]==g0[t]for t in range(1,9))for u in (G[0],G[2]))),('only_minus',any(G[0][t]==g0[t]for t in range(1,9))and all(G[2][t]!=g0[t]for t in range(1,9)))]:
                        if yes:
                            count[sg,desc]+=1;examples.setdefault((sg,desc),cat)
    save('kicks','ring direction position active neutral_position gap smaller nominal larger',catalog)
    save('kick_examples','branch criterion ring direction position active neutral_position gap smaller nominal larger',[[a,b,*v]for (a,b),v in sorted(examples.items())])
    save('kick_stats','direction test records',[[*k,v]for k,v in sorted(count.items())])
    print('kicks',count,flush=True)
def repeat():
    answers=[];stats=Counter();witness={};tot=Counter()
    for r in csv.DictReader(open(out/'kicks.csv')):
        lines=[tuple(map(int,r[k].split('.')))for k in ('smaller','nominal','larger')]
        sg=int(r['direction']); common=[j for j in range(1,9)if len({a[j]for a in lines})==1]
        if not common:continue
        c=common[0]; g=lines[0][-1]
        assert lines[0][c]==1 and len(common)==9-c and g in (1,2)
        tot[sg,g]+=1
        i=int(r['position']);j=int(r['neutral_position']);x=int(r['active']);k=lane(x);h=orient(x)
        w=first(C.read(r['ring']),sg)
        i,j,w=tracked(w,i,j,k,sg,8,True)
        assert w[i]&k==x and w[j]&k==k
        gg,_,_=tracked(w,i,j,k,sg,8)
        for delta in (-1,1):
            m=(j+h*delta)%len(w)
            if w[m]&k:continue
            z=list(w);z[j]^=k;z[m]|=k
            u,_,_=tracked(tuple(z),i,m,k,sg,8)
            assert u[0]==gg[0]+delta
            hits=[t for t in range(1,9)if gg[t]==u[t]]
            key=(sg,g,delta)
            stats[key+(int(bool(hits)),int(u[-1]==gg[-1]),int(len(set(gg))==1))]+=1
            text=lambda a:'.'.join(map(str,a))
            row=[r['ring'],sg,r['position'],c,g,fmt(w),i,j,delta,fmt(z),text(gg),text(u),hits[0] if hits else '']
            answers.append(row)
            witness.setdefault((sg,g,delta,int(bool(hits))),row)
    print('joint end',tot,'repeat',stats,flush=True)
    cols='ring direction position first_equal end_gap mask8 active_pos neutral_pos movement intervention normal_after shifted_after first_equal_again'
    save('repeat',cols,answers)
    save('repeat_examples',cols,witness.values())
    save('repeat_stats','direction gap movement rejoin_once rejoin_end stayed records',[(*k,v)for k,v in sorted(stats.items())])
def encode(w,i,j):
    v=C.rot(w,i)
    tag=(j-i)%len(w)
    words=[(x,idx==tag)for idx,x in enumerate(v) if x]
    holes=[];non=[k for k,x in enumerate(v)if x]
    for a,b in zip(non,non[1:]+[len(w)]):
        holes.append(b-a-1)
    return words,holes
def build(a,b,r,k):
    seq=[]
    for (s,neutral),size,inc in zip(a,b,r):
        if neutral:j=len(seq)
        seq.append(s);seq.extend([0]*(size+k*inc))
    return tuple(seq),j
def certify(q,i,j,k,sg,T=16):
    g,e,words=tracked(q,i,j,k,sg,T+1)
    a,b,u=tracked(q,i,j,k,sg,T,True)
    A,B=encode(u,a,b)
    c,d,v=tracked(u,a,b,k,sg,1,True)
    U,V=encode(v,c,d)
    if U!=A:return 'shape',g,[]
    inc=[v-u for u,v in zip(B,V)]
    if any(i<0 for i in inc):return 'moves',g,[]
    if any(i and s<8 for (i,s) in zip(inc,B)):return 'short',g,[]
    if g[-1]!=g[-2]:return 'drift',g,[]
    for n in (0,2):
        fixed,end=build(A,B,inc,n)
        exp,e=build(A,B,inc,n+1)
        x,y,z=tracked(fixed,0,end,k,sg,1,True)
        assert C.rot(z,x)==exp and (y-x)%len(z)==e
        assert C.cyclic(z)==C.cyclic(step(fixed,sg))
        assert (orient(fixed[0]&k)*end)%len(fixed)==g[-1]
    return 'fixed',g,[fmt(x for x,flag in A),next(h for h,p in enumerate(A)if p[1]),'.'.join(map(str,B)),'.'.join(map(str,inc))]
def tails():
    summary=Counter();proof=[]
    for r in csv.DictReader(open(out/'repeat.csv')):
        sg=int(r['direction']);i=int(r['active_pos']);j=int(r['neutral_pos']);delta=int(r['movement'])
        z=C.read(r['mask8']);v=C.read(r['intervention'])
        k=(z[j]^v[j]);assert k in(5,10)
        y=(j+delta*orient(z[i]&k))%len(z)
        result=[]
        for variant,w,J in [(0,z,j),(1,v,y)]:
            key,dist,c0=certify(w,i,J,k,sg);result.append((key,dist))
            summary[variant,key]+=1
            proof.append((r['ring'],sg,r['position'],delta,variant,key,'.'.join(map(str,dist)),*(c0 if c0 else ('',)*4)))
        (p,t),(q,u)=result
        summary[sg,p,q,any(x==y for x,y in zip(t,u))]+=1
    print(summary)
    save('tail_proof','ring direction position movement variant category gaps positions neutral_order zero_runs increments',proof)
if __name__=='__main__':
    census();kicks();repeat();tails()
