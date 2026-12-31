"""Independently execute the E-only solutions and check the two-bit decoder."""
from pathlib import Path
exec((Path(__file__).parent/'execute.py').read_text().split('rows=[];no=')[0])
book={z['key']:int(z['symbol']) for z in read(out/'codebook.csv') if (z['budget'],z['add_clean'],z['signal'])==('10','1','D20recent')}
assert len(book)==752 and len(set(book.values()))==4
lookup={};routes=[]
for y,xs in sorted(fibres(10,True).items()):
    for x in sorted(xs):
        k=enc(d[x][:20]);c=book.get(k,0)
        assert (y,c) not in lookup
        lookup[y,c]=x
        if len(xs)>1:routes.append([encode(y),c,encode(x),k,int(y==x)])
write('routing20.csv','Y symbol X key20 untouched',routes)
for i,x,y,b,path in items:
    observed=path[-1].split(':')[1]; post=step(decode(observed))[0]
    masks=hist(word(path[0].split(':')[1]))+[mask(j.split(':')[1]) for j in path]
    key=enc([len(u)-len(v)+8 for u,v in zip(masks[-21:-1],masks[-20:])][::-1])
    assert lookup[previous(post),book.get(key,0)]==x and key==enc(d[x][:20])
for x in clean:assert lookup[x,book.get(enc(d[x][:20]),0)]==x
def play(i,T,edits,record):
    z=raw[i];a=decode(z['preI']);u=v=decode(z['other'])
    plan={}
    for m in record.strip('/').split('/'):
        when,s=m.split('@');plan[int(when)]=[(int(k),p) for k,p in re.findall(r'(\d+)([AB])',s)]
    assert min(plan)>0 and max(plan)<T<=72 and sum(map(len,plan.values()))==edits
    diff=[];delta=0j;r=cmath.exp(1j);alpha=None
    for t in range(T+72):
        b,e,_=next_frame(a);q,h,_=next_frame(u);p,k,_=next_frame(v)
        assert e==h==k
        if t in plan:p=apply_post(p,plan[t])
        if len(p)!=len(q) and t<T:diff.append(t)
        delta=r*delta+(r-1)/2*((len(v)-len(p))-(len(a)-len(b)))
        a,u,v=b,q,p
        if t+1==T:alpha=abs(delta)
        if t+1>=T:assert same(a,v)
    assert diff and abs(abs(delta)-alpha)<1e-10
    return diff[0],alpha
verified=[];seen=set();targets={int(z['row']) for z in read(out/'relax.csv')}
for p in sorted(out.glob('meet*.csv')):
    rows=list(read(p));assert {int(z['row']) for z in rows}==targets-seen
    for z in rows:
        if z['verdict']!='1':continue
        i=int(z['row']);T=int(z['T']);price=int(z['edits'])
        f,b=play(i,T,price,z['plan'])
        seen.add(i);verified.append([i,T,price,f,b,z['plan']])
write('approved.csv','row horizon price first_length_diff_after_step delta_abs program',sorted(verified))
print('Checked clock-only plans',len(verified),C.Counter(q[1] for q in verified),'missing',len(targets-seen))
for z in read(out/'clock.csv'):
    if int(z['hit'])>0:play(int(z['row']),int(z['hit']),int(z['cost']),z['plan'])
assert len(seen)==583
tight={}
for path in sorted(out.glob('tight*.csv')):
    rows=list(read(path));assert {int(z['row']) for z in rows}==targets-set(tight)
    for z in rows:
        assert z['verdict'] in ('0','1')
        if z['verdict']=='0':continue
        i=int(z['row']);T=int(z['T']);price=int(z['edits'])
        f,b=play(i,T,price,z['plan'])
        key=word(raw[i]['other']),word(raw[i]['preI'])
        r=(encode(key[0])*2).find(raw[i]['other']);assert r>=0
        assert key not in available
        available[key]=(r,z['plan'])
        tight[i]=[i,T,price,f,b,z['plan']]
write('optimal_checked.csv','row horizon price first_length_diff_after_step delta_abs program',[tight[i] for i in sorted(tight)])
assert len(tight)==583 and len(available)==28838
print('Cost inside tested horizons',C.Counter(z[1] for z in tight.values()),C.Counter(z[2] for z in tight.values()))
# Compile one action at each cyclic live word and emitted symbol. Zero means no action in the last column only.
verified_programs={}
for row in read(out/'execution.csv'):
    i=int(row['row']);k=word(row['Y']),word(row['X'])
    ref=(int(row['rotate_left']),row['program']) if row['success']=='1' else available[k]
    assert available[k]==ref
    verified_programs[k]=72 if row['success']=='1' else tight[i][1]
program=[]
for (y,c),x in sorted(lookup.items()):
    if x==y:
        assert (y,x) not in available
        continue
    shift,actions=available[y,x]
    program.append([encode(y),c,encode(x),shift,verified_programs[y,x],actions])
write('controller.csv','Y symbol X rotate_left verified_at program',program)
assert len(program)==28838
# Detector uses consecutive mask changes with 20 previous drives. Its predicted exit is built from clean data only.
pred={(O(x),d[x][:20]):O(nxt[x]) for x in clean}
assert len(pred)==31428
for x in clean:
    h=hist(x)+[O(x),O(nxt[x])]
    u=bytes([len(a)-len(b)+8 for a,b in zip(h[:-2],h[1:-1])][::-1])
    assert pred[h[-2],u]==h[-1]
def control(seq,post):
    mem=b'';v=seq[0]
    for j,w in enumerate(seq[1:]):
        if len(mem)==20 and pred[v,mem]!=w:
            assert j==len(seq)-2
            y=previous(post);c=book.get(enc(mem),0)
            x=lookup[y,c]
            return x,available[y,x]
        mem=(bytes([len(v)-len(w)+8])+mem)[:20];v=w
    return None
for i,x,y,b,path in items:
    observed=[p.split(':')[1] for p in path];post=step(decode(observed[-1]))[0]
    seq=hist(word(observed[0]))+[mask(v) for v in observed]+[O(post)]
    inferred,plan=control(seq,post)
    assert inferred==x and plan==available[y,x]
print('End-to-end selection passed',len(items),'faults and',len(clean),'clean windows')
