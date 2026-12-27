"""R130 x Vlasov, launch and readout tests. Python 3.10+, standard library."""
import csv,gzip,json,sys
from pathlib import Path
from collections import Counter,defaultdict
import itertools as it
from functools import lru_cache
assert __debug__
root=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
sys.path.insert(0,str(root/'base/code'))
import vtorus as V
L=32;T=64;W=7;O=13
def load(p):return list(csv.DictReader((root/p).open()))
def save(stem,head,rows):
    with (out/(stem+'.csv')).open('w',newline='')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(head.split());w.writerows(rows)
def index(x,y):return (y+O)%L*L+(x+O)%L
def coords(k):return k%L-O,k//L-O
def loc(r,s):return index(int(r[s+'x']),int(r[s+'y']))
def toint(a):return sum(n<<(j*L)for j,n in enumerate(a))
def parity(C):
    g=defaultdict(list)
    for a,i,b,j,k in C:
        g[a,i].append(((b,j),k));g[b,j].append(((a,i),k))
    col={};m=0
    for x in sorted(g):
        if x in col:continue
        m+=1;col[x]=0;q=[x]
        for f in q:
            for u,v in g[f]:
                if u not in col:col[u]=col[f]^v;q.append(u)
                else:assert col[u]==col[f]^v
    return col,m
def bits(s):return ''.join(map(str,s))
C=[(a,int(i)-1,b,int(j)-1,int(k))for a,i,b,j,k in (r.values()for r in load('base/inputs/constraints.csv'))]
assert Counter(k for a,i,b,j,k in C)=={0:8581,1:334}
def table():
    schemas={};rows=[];weighted=[];control=[]
    starts={}
    with gzip.open(root/'base/data/named.csv.gz','rt')as f:
        for r in csv.DictReader(f):
            if r['Bplus']=='1' and r['t']=='1': starts[r['Z']]=(r['Kprev'],r['C5'],r['C10'])
    assert len(starts)==12630
    for label in ['single','double']:
        d={r['Z']:int(r['class'])for r in load('base/inputs/'+label+'_starts.csv')}
        seed={}
        assert set(starts)==set(d)
        for z,k in sorted(starts.items()):
            key=k if label=='single'else k[:1]
            assert seed.setdefault(key,d[z])==d[z]
        B=[(d[x],i,d[y],j,k)for x,i,y,j,k in C];counts=Counter(B)
        weighted.extend([label,*v,k]for v,k in sorted(counts.items()))
        meta=json.loads((root/('base/inputs/'+label+'.json')).read_text())
        words=meta['words'];assert all(int(words[a][i])^int(words[b][j])==k for a,i,b,j,k in B)
        col,m=parity(B);assert m==1
        forced=[''.join(str(col.get((u,i),'-'))for i in range(W)) for u in range(4)]
        assert all(words[u][i]==str(v) for (u,i),v in col.items())
        rows.extend([label,u,len(seed),sum(v==u for v in d.values()),forced[u],words[u],len(col),28-len(col),m]for u in range(4))
        # Recalculate former protocol fields at all seven queries without lookup at readout.
        side=meta['L']
        for sign in (1,-1):
            generated=[]
            for phase,delay in meta['points']:
                first=(8 if sign>0 else side-3)+delay
                v=V.initial(side,phase);w=''
                for t in range(1,first+W):
                    nxt=V.step(v,sign,side,2)
                    assert V.step(nxt,-sign,side,2)==v
                    v=nxt
                    if t<first:continue
                    ps=list(V.coloured(v));dist=set()
                    for (x,y,a),(u,h,b) in it.combinations(ps,2):
                        if {a,b}=={1,2} and (x==u or y==h):
                            j=abs(x-u)+abs(y-h);dist.add(min(j,side-j))
                    w+=str(int(any(k[1] in dist for k,threshold in meta['features'])))
                generated.append(w)
            assert generated==words
            e=sum((generated[a][i]!=generated[b][j])for a,i,b,j,k in B if k==0)
            n=sum((generated[a][i]!=generated[b][j])for a,i,b,j,k in B if k)
            assert (e,n)==(0,334)
            control.append([label,sign,side,' '.join(generated),e,n])
        schemas[label]=(col,d)
    save('classes','protocol class input_keys starts forced word constrained free components',rows)
    save('weights','protocol class1 age0_1 class2 age0_2 xor multiplicity',weighted)
    save('controls','protocol sign side words broken_equalities separated',control)
    print('controls',control,'classes',rows,flush=True)
    return schemas,starts
def film(r,h,d):
    grid=r['grid'].replace('u',str(1+h//2)).replace('v',str(1+h%2));mode=int(r['mode'])
    z=V.toboard([(x%4+O,x//4+O,int(c))for x,c in enumerate(grid)if int(c)],L)
    state=tuple(map(toint,z));frames=[]
    for t in range(T+1):
        p,x=state
        nxt,f=advance(state[::d],mode);nxt=nxt[::d]
        back,g=advance(nxt[::-d],mode)
        assert back[::-d]==state
        if t<12:
            z=V.step(z,d,L,mode)
            assert tuple(map(toint,z))==nxt
        frames.append((p,x,f));state=nxt
    return frames
def bridges(r,q):
    # q has 4 inputs x 65 times x [p,x,f on the outgoing step]
    M=loc(r,'m');R=loc(r,'r');s=int(r['t']);end=s+int(r['delay'])
    for k in range(4):
        p,x,f=q[k][s];assert ((p>>M)&1)+2*((x>>M)&1)==int(r['med_colors'][k])
        assert ((q[k][end-1][2]>>R)&1)==int(r['native_flips'][k])
def films():
    tab=load('data/verify/verified.csv')
    for r,b in zip(tab[::2],tab[1::2]):
        assert r['id']==b['id']and r['sign']=='1'and b['sign']=='-1'
        q=[film(r,h,1)for h in range(4)]
        rev=[film(b,h,-1)for h in range(4)]
        assert all((x,p,f)==rev[3-h][t] for h in range(4)for t,(p,x,f)in enumerate(q[h]))
        bridges(r,q);bridges(b,rev)
        yield r,q
ALL=(1<<(L*L))-1
def options(q):
    # Restricted, immutable local readings. Masks 1,2,3 indicate membership. Complement is implicit.
    for reader in range(1,9):
        def v(p,x,f):
            if reader==8:return f
            return (p&~x if reader&1 else 0)|(x&~p if reader&2 else 0)|(p&x if reader&4 else 0)
        yield reader,[[v(*z)for z in sub]for sub in q]
def scan_fixed(r,q,schemas):
    # Solve simultaneously at all 1024 addresses by packed bitsets.
    M=loc(r,'m');R=loc(r,'r')
    results=[];hist=Counter();id=int(r['id']);m=int(r['mode'])
    for code,signals in options(q):
        for label,(col,_) in schemas.items():
            for perm in it.permutations(range(4)):
                # All companion fields are simulated separately then used in the equivalent J coordinates.
                rules=[(signals[perm[a]],i,k)for (a,i),k in col.items()]
                for h in range(T+2-W):
                    ones=zeros=ALL
                    for s,i,k in rules:
                        o=s[h+i]
                        if k:ones&=o;zeros&=~o
                        else:ones&=~o;zeros&=o
                        if (ones|zeros)==0:break
                    for complement,mask in [(0,ones),(1,zeros)]:
                        if not mask:continue
                        while mask:
                            z=(mask&-mask).bit_length()-1;mask^=1<<z
                            words=[''.join(str(complement^((signals[u][h+i]>>z)&1))for i in range(W))for u in perm]
                            role='M'if z==M else 'R'if z==R else 'other'
                            hist[label,code,role]+=1
                            results.append([id,m,label,code,role,h,*coords(z),bits(perm),complement,*words])
    return results,hist
"""Variable elimination from Bridge_906/code/search.py, unchanged core."""
from collections import defaultdict
import itertools
def prepare(rules):
    g=defaultdict(set);edges=defaultdict(list);conf=set()
    for a,i,b,j,k in rules:
        assert a!=b
        g[a].add(b);g[b].add(a)
        edges[a,b].append((i,j,k));edges[b,a].append((j,i,k))
        if k:conf.add(a)
    seen=set();prepared=[]
    for x in sorted(g):
        if x in seen:continue
        q=[x];seen.add(x)
        for a in q:
            for b in sorted(g[a]):
                if b not in seen:seen.add(b);q.append(b)
        plan=[];rem={a:g[a].copy() for a in q}
        while rem:
            a=min(rem,key=lambda z:len(rem[z]))
            near=tuple(sorted(rem.pop(a)))
            eqs=tuple((h,i,j,k)for h,b in enumerate(near)for i,j,k in edges[a,b])
            plan.append((a,near,eqs))
            if near:
                # Register a table at its next eliminated variable below.
                for b in near:rem[b]=rem[b].union(near)-{b,a}
        tabs=defaultdict(list);rank={a:i for i,(a,*_)in enumerate(plan)};final=[]
        for a,near,eqs in plan:
            kids=tuple((u,tuple((-1 if b==a else near.index(b))for b in nb))for u,nb in tabs[a])
            final.append((a,near,eqs,kids))
            if near:tabs[min(near,key=rank.get)].append((a,near))
        prepared.append((len(set(q)&conf),len(q),final))
    return sorted(prepared,reverse=True)
def decide(words,plans):
    # Eliminate start variables one by one, retaining the compatible neighbour tuples.
    domain=range(len(words));pre=[tuple(int(i)for i in w)for w in words]
    allmask=(1<<len(words))-1
    sup=[[sum(1<<j for j,w in enumerate(pre)if w[i]==c)for c in (0,1)]for i in range(len(words[0]))]
    answer={};constant=next((i for i,w in enumerate(words)if len(set(w))==1),None)
    for nc,n,plan in plans:
        if nc==0 and constant is not None:
            answer.update({a:constant for a,*_ in plan});continue
        saved={}
        for a,near,eqs,kids in plan:
            ok={}
            for ns in itertools.product(domain,repeat=len(near)):
                mask=allmask
                for h,i,j,k in eqs:
                    mask&=sup[i][pre[ns[h]][j]^k]
                    if not mask:break
                while mask:
                    ix=(mask&-mask).bit_length()-1
                    if all(tuple(ix if h==-1 else ns[h]for h in refs) in saved[u] for u,refs in kids):
                        ok[ns]=ix;break
                    mask&=mask-1
            if not ok:return None
            saved[a]=ok
        for a,near,*_ in reversed(plan):
            answer[a]=saved[a][tuple(answer[b]for b in near)]
    return answer


row=(1<<L)-1
low=sum(1<<(L*y)for y in range(L));high=low<<(L-1)
def advance(z,m):
    p,x=z
    a=((x&~high)<<1)|((x&high)>>(L-1));b=((x&~low)>>1)|((x&low)<<(L-1))
    h=a|b
    c=((x<<L)&ALL)|(x>>(L*L-L));d=(x>>L)|((x&row)<<(L*L-L))
    veto=((h<<L)&ALL)|(h>>(L*L-L))|(h>>L)|((h&row)<<(L*L-L))
    fe=a^b^c^d;se=(a&b)^(c&d)^((a^b)&(c^d))
    f=((fe&~se)if m==1 else fe^se)&~veto
    return (x,p^f),f
def replace(z,i,j):
    return tuple((k&~(1<<i))|((j>>b&1)<<i) for b,k in enumerate(z))
def interventions(r,q,rows,schemas):
    if not rows:return [],[]
    M=loc(r,'m');R=loc(r,'r');s=int(r['t']);m=int(r['mode']);end=s+int(r['delay'])
    sims=[];stat=[]
    def after(z,t):
        ret={}
        for k in range(t,T+1):
            nxt,f=advance(z,m);ret[k]=(*z,f);z=nxt
        return ret
    for tr in q:
        z=tr[s][:2]
        cfg={'actual':after(z,s)}
        assert all(cfg['actual'][t]==tr[t]for t in range(s,T+1))
        for h in range(4):cfg['M'+str(h)]=after(replace(z,M,h),s)
        # Intervene on receipt by changing only R's native action.
        p,x,f=tr[end]
        for h in [0,1]:
            bit=tr[end-1][2]>>R&1
            cfg['F'+str(h)]=after((p,x^((bit^h)<<R)),end)
        sims.append(cfg)
    reports=[];qs=[]
    for rid,hit in rows:
        k,m,label,code,role,t,x,y,order,inv,*w=hit;z=index(x,y)
        col,d=schemas[label]
        assert t>=end
        def words(key):
            projected=[]
            for a in order:
                v=sims[int(a)][key];word=''
                for j in range(t,t+7):
                    p,x,f=v[j];c=(p>>z&1)+2*(x>>z&1)
                    word+=str(inv^((code>>(c-1)&1) if c else 0) if code!=8 else inv^(f>>z&1))
                projected.append(word)
            return projected
        values={key:words(key)for key in sims[0]}
        assert values['actual']==w
        def score(w):
            eq=sep=0
            for a,i,b,j,k in C:
                u=w[d[a]][i]!=w[d[b]][j]
                if k:sep+=u
                else:eq+=u
            return eq,sep
        for name,v in values.items():
            eq,sep=score(v)
            if name=='actual':assert eq==0 and sep==334
            reports.append([rid,k,name,eq,sep,*v])
        # Direct role of the predicate 'third' on the complete constrained part of the output.
        bytype=Counter()
        for a,i in col:
            tab=''.join(values['M'+str(u)][a][i]for u in range(4))
            bytype[min(tab,tab.translate(str.maketrans('01','10')))]+=1
        qs.append([rid,k,len(col),bytype['0000'],bytype['0001'],sum(bytype.values())-bytype['0000']-bytype['0001']])
    return reports,qs
def solve_words(words,p):
    first,rest=p
    for i,part in enumerate(first):
        if decide(words,[part])is None:
            first.insert(0,first.pop(i));return None
    return decide(words,first+rest)
def plans(constraints):
    ps=prepare(constraints)
    return sorted([p for p in ps if p[0]],key=lambda p:p[1]),[p for p in ps if not p[0]]
def reduce(base):
    qs=[]
    for a,i,b,j,k in C:
        if base[a]==base[b]:assert i==j and k==0
        else:qs.append((base[a],i,base[b],j,k))
    return plans(qs)
def uncon(db,bases):
    short=plans([e for e in C if max(e[1],e[3])<3])
    alt=[];allowed=set()
    for n in (3,4):
        for words in it.combinations([''.join(w)for w in it.product('01',repeat=3)],n):
            yes=solve_words(words,short)is not None
            if yes:allowed.add(words)
            alt.append([' '.join(words),n,int(yes)])
    assert len(allowed)==22 and all(len(w)==4 for w in allowed)
    save('prefix','words depth3_alphabet possible',alt)
    pp=plans(C)
    summary=[];hits={};raw=[]
    for words,recs in sorted(db.items()):
        prefix=tuple(w[:3]for w in words)
        if prefix not in allowed:continue
        result=solve_words(words,pp)
        summary.append([*words,len(recs),int(result is not None)])
        if result is None:continue
        assert all((words[result[a]][i]!=words[result[b]][j])==k for a,i,b,j,k in C)
        hits[words]=recs
    print('prefix, full Z',len(db),len(summary),len(hits),flush=True)
    save('loose_candidates','word1 word2 word3 word4 count full_Z',summary)
    return hits

def evaluate(db,bases):
    rows=[];solutions=[];first={}
    for label,base in bases.items():
        pc=reduce(base)
        for words,recs in sorted(db.items(),key=lambda k:(-max(int(r[5])for r in k[1]),k[0])):
            ans=solve_words(words,pc)
            if ans is None:continue
            assert all((words[ans.get(base[a],0)][i]!=words[ans.get(base[b],0)][j])==k for a,i,b,j,k in C)
            for r in recs:rows.append([label,*r])
            if not (any(int(r[0])==24 for r in recs)or any(int(r[0])==48 and int(r[3])==8 for r in recs)):continue
            first[label]=words
            # Any order of the four launches is allowed by the new calibration.
            r=next(r for r in recs if int(r[0]) in (24,48));lookup={w:i for i,w in enumerate(r[-4:])}
            assignment={z:lookup[words[ans.get(base[z],0)]]for z in sorted(base)}
            assert all((r[-4:][assignment[a]][i]!=r[-4:][assignment[b]][j])==k for a,i,b,j,k in C)
            solutions.extend((label,*r[:6],z,v)for z,v in assignment.items())
            analyze_real(label,r,assignment)
    save('calibrated','input id mode role reader first event w11 w12 w21 w22',rows)
    save('choice','input id mode role reader first event Z launch',solutions)

def words_at(a,z,h):return tuple(''.join(str((o>>z)&1)for o in k[h:h+W]) for k in a)
def prefix_inputs(r,q):
    db=defaultdict(list)
    if True:
        for code,a in options(q):
            for role in ('m','r'):
                z=loc(r,role);event=int(r['t'])+(0 if role=='m'else int(r['delay'])-1)
                for h in range(T+2-W):
                    words=words_at(a,z,h);pre={w[:3]for w in words}
                    if len(pre)<4:continue
                    db[tuple(sorted(words))].append([r['id'],r['mode'],role,code,h,int(h<=event<h+W),*words])
    return db

witnesses=[]
def analyze_real(label,record,assignment):
    uid,mode,role,reader,h,event=record[:6]
    original=record[6:]
    reader=int(reader);h=int(h)
    r=next(r for r in load('data/verify/verified.csv')if int(r['id'])==int(uid) and r['sign']=='1')
    pos=loc(r,role);s=int(r['t']);end=s+int(r['delay']);mode=int(mode)
    M=loc(r,'m');R=loc(r,'r')
    def generate(hypothesis,a):
        grid=r['grid'].replace('u',str(1+a//2)).replace('v',str(1+a%2))
        state=tuple(map(toint,V.toboard([(x%4+O,x//4+O,int(c))for x,c in enumerate(grid)if int(c)],L)))
        word=history=''
        for t in range(h+W):
            if t==s and hypothesis[0]=='M':
                state=replace(state,M,int(hypothesis[1]))
            p,x=state
            state,f=advance(state,mode)
            if t+1==end and hypothesis[0]=='F':
                opt=int(hypothesis[1]);diff=opt^(f>>R&1)
                state=(state[0],state[1]^(diff<<R));f^=diff<<R
            if t>=h:
                c=(p>>pos&1)+2*(x>>pos&1)
                v=(f>>pos&1)if reader==8 else (reader>>(c-1)&1)if c else 0
                word+=str(v);history+=str(c)
        return word,history
    for choice in ('actual','M0','M1','M2','M3','F0','F1'):
        words,history=zip(*(generate(choice,a)for a in range(4)))
        if choice=='actual':assert list(words)==list(original)
        eq=n=0
        for u,i,v,j,k in C:
            a=words[assignment[u]][i]!=words[assignment[v]][j]
            if k:n+=a
            else:eq+=a
        if choice=='actual':assert eq==0 and n==334
        witnesses.append([label,uid,role,reader,h,choice,eq,n,*words,*history])
def main():
    schemas,starts=table()
    hits=[];tot=[];cnt=Counter();reports=[];qs=[];db=defaultdict(list)
    for r,q in films():
        pp,h=scan_fixed(r,q,schemas)
        a,b=interventions(r,q,list(enumerate(pp,len(hits)+1)),schemas)
        hits.extend(pp);cnt.update(h);reports.extend(a);qs.extend(b)
        tot.append([r['id'],r['mode'],len(pp),*([sum(v for (m,k,t),v in h.items()if t==q)for q in ['M','R','other']])])
        for words,observations in prefix_inputs(r,q).items():db[words].extend(observations)
    print('fixed',cnt,flush=True)
    save('fixed_hits','id mode protocol reader role first x y permutation invert w0 w1 w2 w3',hits)
    save('fixed_summary','id mode count M R other',tot)
    save('perturb','hit id intervention broken_equalities separated w0 w1 w2 w3',reports)
    save('responses','hit id constrained unchanged only_3 other',qs)
    save('distinct_starts','id mode role reader first event w11 w12 w21 w22',[r for k,v in db.items()for r in v])
    loose=uncon(db,{})
    evaluate(loose,{'K':{z:k[:1]for z,k in starts.items()},'KC':starts})
    save('calibrated_interventions','input id role reader first intervention broken_equalities separated w11 w12 w21 w22 c11 c12 c21 c22',witnesses)
    print('all checks PASS')
"""Blind, causal temporal readings of N, using only one original site and one shared time rule."""
def test():
    schemas,_=table();summary=Counter();first={};M=12;hit={};records=[]
    for r,q in films():
        for role in ('m','r'):
            pos=loc(r,role)
            N=[[(p&x)>>pos&1 for p,x,f in tr]for tr in q]
            H=[]
            for tr in N:
                z=0;word=[]
                for c in tr:z=(z<<1)+c;word.append(z)
                H.append(word)
            for label,(col,_) in schemas.items():
                for perm in it.permutations(range(4)):
                    B=[[H[perm[b]],i,s]for (b,i),s in col.items()]
                    for h in range(T+2-W):
                        lim=min(h+1,M)
                        mp={};bad=False
                        for row,i,s in B:
                            z=row[h+i]&((1<<lim)-1)
                            if z in mp and mp[z]!=s:bad=True;break
                            mp[z]=s
                        if bad:continue
                        k=max(((u^v)&-(u^v)).bit_length() for u,c in mp.items()for v,d in mp.items()if c!=d)
                        assert 1<=k<=lim
                        m={z&((1<<k)-1):s for z,s in mp.items()}
                        summary[label,role,k]+=1
                        priority=k,h,int(r['id']),perm
                        if (label,role)in first and first[label,role]<=priority:continue
                        first[label,role]=priority
                        read=' '.join(format(z,'0%db'%k)+'='+str(s) for z,s in sorted(m.items()))
                        words=[bits(m.get(H[b][h+i]&((1<<k)-1),0)for i in range(7))for b in perm]
                        d=schemas[label][1]
                        assert all(int(words[d[a]][i])^int(words[d[b]][j])==w for a,i,b,j,w in C)
                        hit[label,role]=[label,role,k,int(r['id']),h,bits(perm),read,*words]
    print('temporal',summary,hit,flush=True)
    save('history_count','protocol role minimal_history successes',[(*q,v)for q,v in sorted(summary.items())])
    save('history_first','protocol role minimal_history id first permutation mapping w0 w1 w2 w3',[hit[k]for k in sorted(hit)])
def check24():
    from itertools import product
    uid=24
    rows=[];summary=[]
    markerrows=load('data/verify/verified.csv')
    d={r['Z']:int(r['class'])for r in load('base/inputs/single_starts.csv')}
    code=list(csv.DictReader((out/'history_first.csv').open()))
    case,=[a for a in code if a['protocol']=='single'and a['role']=='m']
    assert int(case['id'])==uid and int(case['first'])==4 and int(case['minimal_history'])==3 and case['permutation']=='0132'
    for sign in (1,-1):
        r,=[r for r in markerrows if r['id']==str(uid) and r['sign']==str(sign)]
        mode=int(r['mode']);s=int(r['t']);end=s+int(r['delay'])
        M=loc(r,'m');R=loc(r,'r')
        for change in ('actual','M0','M1','M2','M3','F0','F1','M_all_off'):
            words=[];traces=[]
            for ix,ch in enumerate(case['permutation']):
                h=int(ch) if sign==1 else 3-int(ch)
                grid=r['grid'].replace('u',str(1+h//2)).replace('v',str(1+h%2))
                z=V.toboard([(x%4+O,x//4+O,int(c))for x,c in enumerate(grid)if int(c)],L)
                states=[]
                def cell(z,j):
                    x=j%L;y=j//L
                    return ((z[0][y]>>x)&1)+2*((z[1][y]>>x)&1)
                def setcell(z,j,c):
                    x=j%L;y=j//L
                    a,b=map(list,z)
                    for k,layer in enumerate((a,b)):layer[y]=(layer[y]&~(1<<x))|((c>>k&1)<<x)
                    return tuple(a),tuple(b)
                for t in range(11):
                    if change.startswith('M') and change!='M_all_off' and t==s:
                        v=int(change[1]);v=v if sign==1 else (v>>1)+2*(v&1)
                        z=setcell(z,M,v)
                    if change=='M_all_off' and cell(z,M)==3:z=setcell(z,M,0)
                    states.append(cell(z,M))
                    z1=V.step(z,sign,L,mode);assert V.step(z1,-sign,L,mode)==z
                    if t+1==end and change.startswith('F'):
                        flip=(1 if sign==1 else 2);old=cell(z,R)
                        target=int(change[1])^int(bool(old&flip))
                        z1=setcell(z1,R,(cell(z1,R)&flip)|(target*(3-flip)))
                    z=z1
                N=[c==3 for c in states]
                word=bits(int(not N[j-2] and (N[j-1] or N[j]))for j in range(4,11))
                words.append(word);traces.append(bits(map(int,N)))
                rows.append([sign,change,ix,1+h//2,1+h%2,bits(states),traces[-1],word])
            eq=sep=0
            for a,i,b,j,k in C:
                diff=words[d[a]][i]!=words[d[b]][j]
                if k:sep+=diff
                else:eq+=diff
            if change=='actual':
                assert words==json.loads((root/'base/inputs/single.json').read_text())['words']
                assert (eq,sep)==(0,334)
            summary.append([sign,change,eq,sep,*words])
    assert [q[1:]for q in summary[:8]]==[q[1:]for q in summary[8:]]
    save('marker24','sign test class u v colors_0_to_10 N_0_to_10 word',rows)
    save('marker24_tests','sign test equalities_broken separated w0 w1 w2 w3',summary)
if __name__=='__main__':main();test();check24()
