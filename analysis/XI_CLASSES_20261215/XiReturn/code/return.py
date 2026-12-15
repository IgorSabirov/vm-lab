"""Exact finite experiments on two sign pairs per site, no imports from XiBirth."""
from pathlib import Path
import itertools as it, csv,sys,math
from collections import Counter
from functools import lru_cache
out=Path(sys.argv[1])
def table(name,cols):
    f=(out/(name+'.csv')).open('w',newline='')
    w=csv.writer(f,lineterminator='\n')
    w.writerow(cols.split())
    return f,w
cp,c=table('comparison','claim_id attempt key unit expected actual abs_error rel_error tolerance status')
def check(id,key,unit,ref,y):
    match=ref==y; num=type(ref)==int
    c.writerow([id,'run',key,unit,ref,y,abs(ref-y) if num else int(not match), '0' if num and ref else 'NA',0,'PASS' if match else 'FAIL'])
    if not match:raise AssertionError((id,key,ref,y))
# Each pair encoded by its two component signs. Plus sign = set bit.
labels=['--','-+','+-','++']
swap=(0,2,1,3)
def bg(n):return ((2,)*n,)*2
def prepare(n,indices):
    z=[2]*(2*n)
    for k in indices:z[k//2]^=2 if k%2==0 else 1
    return tuple(z[:n]),tuple(z[n:])
def word(x):return ''.join(labels[i] for a in x for i in a)
def txt(b):return ' '.join(map(str,sorted(b)))
def obs(x):return tuple(''.join('-00+'[v] for v in a) for a in x)
empty=frozenset()
@lru_cache(4096)
def local(x):
    g,e=x
    return frozenset(i for i,(a,b) in enumerate(zip(g,e)) if a in (1,2) and a+b==3)
@lru_cache(4096)
def send(x,b):
    g,e=x
    gp=tuple((i&2)+(j&1) for i,j in zip(e[-1:]+e[:-1],e[1:]+e[:1]))
    ep=tuple(swap[a] if i in b else a for i,a in enumerate(g))
    return (gp,ep)
def path(x,rule='normal',at=-1):
    n=len(x[0]);b=empty;hist=[];first=None
    for t in range(4*n):
        if (rule=='clear' or (rule=='once' and t==at) or (rule=='tail' and t>=at)
            or (rule=='pulse' and (first is None or t!=first+1))):b=empty
        active=(b|local(x)) if rule!='off' else empty
        if active and first is None:first=t
        hist.append((x,b,active))
        x,b=send(x,active),active
    return hist,x
def events(p):
    return ' '.join(str(t)+':'+str(i) for t,(_,b,a) in enumerate(p) for i in sorted(a-b))
def equivalent(a,b):
    return a[1]==b[1] and all(x[0]==y[0] and x[2]==y[2] for x,y in zip(a[0],b[0]))
def target(p):
    # Two antipodal active turns, unchanged field and effective turns on a further step.
    h,x=p;n=len(x[0]);b=h[-1][2]
    if n%2 or len(b)!=2 or max(b)-min(b)!=n//2:return False
    return x==h[-1][0] and local(x)==b and send(x,b)==x
def address(r):return tuple(map(int,r['flipped'].split()))
def verify_AB():
    source=list(csv.DictReader(open('inputs/A3_new.csv')))
    keys={(int(r['n']),address(r)) for r in source}
    assert keys=={(n,ij) for n in range(3,17) for k in range(3) for ij in it.combinations(range(4*n),k)}
    assert len(source)==len(keys)==12208
    a,w=table('pairs','n i j t_first layer active_normal active_clear active_pulse equal_clear equal_pulse')
    f,s=table('counts','n pairs first_G first_E normal clear pulse equal_pulse')
    counts={n:Counter() for n in range(4,17,2)}
    for row,r in enumerate(source,2):
        n=int(r['n']);ij=address(r);x=prepare(n,ij)
        full=path(x);h,y=full
        check('A',f'{row}:events','addresses',r['events'],events(h))
        check('A',f'{row}:last_state','signs',r['last_state'],word(y))
        check('A',f'{row}:final_m','signs',int(r['final_m']),sum((v^2).bit_count() for pair in y for v in pair))
        if n%2 or len(ij)!=2:continue
        z=counts[n];z['pairs']+=1
        clear=path(x,'clear');pulse=path(x,'pulse')
        ok,oc,op=map(target,[full,clear,pulse])
        tick=next((t for t,(_,b,u) in enumerate(h) if u),-1);layer='-'
        if tick!=-1:
            state,_,a0=h[tick];v,=a0
            layer='G' if state[0][v]==1 else 'E';z[layer]+=1
        expected=ij[0]>=2*n and ij[0]%2==0 and ij[1]==ij[0]+1
        eqc=equivalent(full,clear);eqp=equivalent(full,pulse)
        assert op==ok==(tick>=0) and oc==expected==(layer=='E')
        assert eqp and eqc==(layer!='G')
        if layer=='G':assert clear[1]==bg(n) and h[tick+1][0]==bg(n)
        if layer=='E':assert tick==0
        z['normal']+=ok;z['clear']+=oc;z['pulse']+=op;z['eqp']+=eqp
        w.writerow([n,*ij,tick,layer,int(ok),int(oc),int(op),int(eqc),int(eqp)])
    for n,z in counts.items():
        vals=[z[k] for k in ['pairs','G','E','normal','clear','pulse','eqp']]
        s.writerow([n,*vals])
        for tag,r,v in zip(('pairs','G','E','normal','clear','pulse','eqp'),[math.comb(4*n,2),n*n-n,n,n*n,n,n*n,math.comb(4*n,2)],vals):
            check('B',str(n)+':'+tag,'pairs',r,v)
    a.close();f.close()
    print('A OK, 12208 inputs. B counts',counts[12],flush=True)
def verify_C():
    f,w=table('erase','n v layer t match_once match_from_t final_target_once final_target_from_t')
    ft,tr=table('events12','layer mode t before effective enabled mG mE field')
    for n in range(4,33,2):
        for v in range(n):
            for L,layer in enumerate(('G','E')):
                j=2*v+2*n*L;x=prepare(n,[j,j+1])
                full=path(x);h,y=full
                assert target(full) and not target(path(x,'off'))
                assert local(y)==frozenset((v,(v+n//2)%n)) and send(y,local(y))==y
                if n==12 and v==0:
                    for mode in ('normal','clear','pulse','off'):
                        p,_=path(x,mode)
                        for t,(a,b,u) in enumerate(p):
                            tr.writerow([layer,mode,t,txt(b),txt(u),txt(u-b),*obs(a),word(a)])
                for t in range(n+4):
                    p=path(x,'once',t);q=path(x,'tail',t)
                    values=[equivalent(full,p),equivalent(full,q),target(p),target(q)]
                    w.writerow([n,v,layer,t,*map(int,values)])
                    assert values==[not(layer=='G' and t==1), not(layer=='G' and t<=1)]*2
                check('C',f'{n}:{v}:{layer}:local','sites',txt(h[-1][2]),txt(local(y)))
    f.close();ft.close()
    rows=list(csv.DictReader(open('inputs/trace12.csv')))
    for name in ['seed','untouched']:
        x=prepare(12,[0,1] if name=='seed' else []);hist,y=path(x);b=hist[-1][2]
        for r in (t for t in rows if t['control']==name):
            t=int(r['t']);z,bb,u=hist[t] if t<len(hist) else (y,b,b|local(y))
            assert (txt(bb),txt(u-bb),*obs(z))==tuple(r[i] for i in ['B_before','new_B','mG','mE'])
            assert ''.join(labels[i]+labels[j] for i,j in zip(*z))==r['field_by_node_GpGmEpEm']
    print('C OK. Samples on 49 ticks agree for both baseline trajectories.',flush=True)
def verify_D():
    f,w=table('fiber','n G0 E0 Gw Ew immediate time_to_repeat cycle_length eventual_register final_equal_target ever_both_necessary')
    for n in range(4,33,2):
        u=n//2; ref=path(prepare(n,[0,1]))[1];dist=Counter()
        for gs,es,gw,ew in it.product((1,2),repeat=4):
            g,e=map(list,ref);g[0],e[0],g[u],e[u]=gs,es,gw,ew
            x=tuple(g),tuple(e)
            assert obs(x)==obs(ref)
            first=local(x);dist[len(first)]+=1
            b=empty;seen={};both=False
            while (x,b) not in seen:
                assert len(seen)<5000
                seen[x,b]=len(seen)
                b=b|local(x);both|={0,u}<=b;x=send(x,b)
            w.writerow([n,*map(labels.__getitem__,(gs,es,gw,ew)),txt(first),len(seen),len(seen)-seen[x,b],txt(b),int(x==ref and b=={0,u} and send(x,b)==x),int(both)])
        for k,val in enumerate([4,8,4]):check('D',f'{n}:{k} immediate','initial states',val,dist[k])
    f.close()
    print('D OK.',flush=True)
def verify_E():
    f,w=table('fixed','n examined fixed fields redundant recovered')
    for n in [3,4]:
        masks=[frozenset(j for j in range(n) if (k>>j)&1) for k in range(2**n)]
        num=red=cnt=rest=0;fields=set()
        for z in it.product(range(4),repeat=2*n):
            x=z[:n],z[n:];r=local(x)
            for b in masks:
                cnt+=1
                if r<=b and send(x,b)==x:
                    num+=1;red+=int(b!=r);fields.add(x)
                    assert send(x,r)==x
                    assert all(send(x,bb)!=x for bb in masks if not r<=bb)
                    rest+=1
        w.writerow([n,cnt,num,len(fields),red,rest])
        check('E',str(n),'states',num,rest)
    f.close()
    print('E OK.',flush=True)
verify_AB();verify_C();verify_D();verify_E()
cp.close()
