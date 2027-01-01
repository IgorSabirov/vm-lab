from verify import variants,hist,mask,scenario
from original import send,local,show,obs,fillings,evolve
from pathlib import Path
from collections import Counter
from itertools import product
import csv,sys
D,O=map(Path,sys.argv[1:3]);O.mkdir(exist_ok=True,parents=True)
def rows(name):
    with (D/(name+'.csv')).open() as f:yield from csv.DictReader(f)
def table(name,head):
    f=(O/(name+'.csv')).open('w',newline='')
    w=csv.writer(f,lineterminator='\n');w.writerow(head.split());return f,w
def mstr(v):return '{'+','.join(str(i) for i in range(v.bit_length()) if v>>i&1)+'}'
def flds(n):
    for q in product([0,1],repeat=n):
        g=tuple(q[i-1]*2+q[i] for i in range(n));e=tuple(q[i]*2+q[i-1] for i in range(n))
        yield (g,e)
    for h in [1,2]:yield ((h,)*n,)*2
zeros={int(r['n']):r for r in rows('zero')};zt={(int(r['n']),r['target']):int(r['at_target']) for r in rows('zero_target')}
ff,f=table('XiFixed','n screen target_G target_E original_R size mask_variants forced possible includes_R exact_R exact_field end_fixed essential_forced essential_possible essential_variants period_hist guaranteed_inclusion guaranteed_equality')
fs,s=table('fixed_totals','n fields projections trivial unique_B robust_nonempty_core robust_nonempty_exact ambiguous projections_with_multiple_fixed_fields projections_with_multiple_fixed_R labelled_preparations')
for n in range(3,13):
    M=(1<<n)-1
    forms={}
    for r in list(rows('stationary_'+str(n)))+[zeros[n]]:
        w=set()
        for (g,e),p in variants(r['G'],r['E']):
            if g in w:continue
            w.add(g); assert g not in forms
            def transform(k):return sum(1<<i for i,j in enumerate(p) if int(r[k])>>j&1)
            forms[g]=(r,*(transform(k) for k in ['forced','possible','forced_essential','possible_essential']))
        assert len(w)==int(r['weight'])
    ys=set();seen=set();ok=set();tally=0;size_total=0
    for x in sorted(flds(n),key=lambda z:(obs(z),z)):
        g,e=obs(x);r,I,A,IE,AE=forms[g];h=mask(local(x));assert g==e and send(x,local(x))==x
        size=int(r['size'])
        if g=='0'*n:
            inc=size if not h else hist(r['mask_hist'])[M]
            eq=hist(r['mask_hist'])[h];exact=zt[n,'alt' if h else 'flow']
        else:
            inc,eq,exact=[int(r[k]) for k in ['count_includes_R','count_exact_R','count_exact_field']]
            assert h==sum(1<<i for i,v in enumerate(g) if v=='0')
        assert (inc==size)==((h&I)==h) and (eq==size)==(I==A==h)
        if n<=5:
            runs=[evolve(y) for y in fillings((g,e))]
            assert [inc,eq,exact]==[sum((mask(b)&h)==h for z,b,t,p in runs),sum(mask(b)==h for z,b,t,p in runs),sum(z==x and p==1 for z,b,t,p in runs)]
        if g not in ys:size_total+=size
        if I:seen.add(g)
        if A==I:ok.add(g)
        ys.add(g);tally+=1
        f.writerow([n,g,*show(x),mstr(h),size,r['num_masks'],mstr(I),mstr(A),inc,eq,exact,r['to_fixed'],mstr(IE),mstr(AE),r['num_essential_masks'],r['period_hist'],int(inc==size),int(eq==size)])
    assert len(ys)==len(forms)==2**n-(-1)**n and tally==2**n+2
    assert len(ok)==2+n*(n%4==0) and len(seen)==n*(n%2==0)
    s.writerow([n,tally,len(ys),2,len(ok),len(seen),len(ok)-2,len(ys)-len(ok),1,int(n%2==0),size_total])
ff.close();fs.close()
fc,c=table('by_mechanism','n projections hidden unique_B unique_B_hidden unique_nonempty_B_hidden unique_B_many_essential many_B_unique_essential unique_B_many_periods unique_B_many_last_times many_B_nonempty_core many_B_empty_core')
summ={int(r['n']):r for r in rows('summary') if r['z']=='-1'}
for n in range(3,9):
    co=Counter()
    with (D/('classes_%d.csv'%n)).open() as f:
        next(f)
        for line in f:
            v=line.rstrip().split(',');w=int(v[4]);z=int(v[5]);b=v[7]=='1';a=v[18]=='1';core=v[8]!='0'
            assert b==(v[8]==v[9]) and a==(v[16]==v[17]) and int(v[6])==1<<z
            for i,flag in enumerate((True,z,b,b and z,b and z and core,b and not a,not b and a,b and ';' in v[13],b and ';' in v[12],not b and core,not b and not core)):
                if flag:co[i]+=w
    assert co[0]==9**n and co[1]==9**n-4**n and co[2]==int(summ[n]['unique']) and co[4]==int(summ[n]['unique_nonempty_with_hidden'])
    print(n,[co[i] for i in range(11)],flush=True)
    c.writerow([n,*[co[i] for i in range(11)]])
fc.close()
