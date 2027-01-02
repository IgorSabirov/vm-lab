"""Lossless integer event ledger. Reconstruct oscillator labels from d at full precision."""
from hybrid_memory import *
import math, gzip, time, collections, json, hashlib, argparse

def tags(w):
    # Both species in the 4 adjacent marked cells. These bits advect with the ports.
    return {name:sum(1<<((j-h)%24) for h in range(4))
            for j,cell in enumerate(G.start(w)) for name,v in cell if v}

def split_mask(op,m):
    v=0
    for cmd,a,b in op:
        if cmd[0]=='S':v|=m[a]|m[b]
    return v

def trigger_mask(op,m):
    # Parts Space.rewrite counts BOTH marked splits and marked joins.
    mask=0
    for cmd,a,b in op:
        assert cmd in ('J1','J2','S1','S2')
        mask|=m[a]|m[b]
    return mask

def opstr(op):return ' '.join('/'.join(p) for p in op) or '-'

def test_core():
    def canon(w):return min(w[i:]+w[:i] for i in range(len(w)))
    n=0
    for row in rows(JW/'inputs/G3.csv'):
        w=row['start']
        for s in (1,-1):
            z=G.start(w)
            sched=row['E'][::s]
            for k in range(72):
                # Reset only auxiliary vertex names. The original source never tests them.
                raw=original.named(tuple(int(v,16) for v in G.show(z)))
                nxt=(original.step if s==1 else original.undo)(raw)
                u,event=observe(z,s)
                assert canon(G.show(u))==canon(original.hx(nxt))
                assert int(sched[k%len(sched)])==event['E']
                assert event['d']==s*(len(nxt)-len(raw))
                assert original.groups(nxt)==(6,4)
                z=u;n+=1
            assert canon(G.show(z))==w
    return n

def trace():
    cases=list(rows(JW/'synch'/'witness_pair.csv'))
    assert len(cases)==9972
    stats=collections.Counter();split_stats=collections.Counter();count=0;ends=[]
    fields='id k branch N_before N_after S J d E I active_A_mask W_A1 split_cuts trigger_cuts alpha_before_re alpha_before_im alpha_re alpha_im'.split()
    with gzip.open(ROOT/'build'/'raw.csv.gz','wt',compresslevel=2,newline='') as raw,open(ROOT/'build'/'projection.csv','w') as cuts,open(ROOT/'results'/'case_1.csv','w') as sample:
        full=csv.writer(raw,lineterminator='\n');full.writerow(fields)
        first=csv.writer(sample,lineterminator='\n');first.writerow(fields)
        proj=csv.writer(cuts,lineterminator='\n')
        proj.writerow('id start k l first_I first_W first_trigger_mask early_cuts cuts72 cuts_at_first first_alpha_norm return_alpha_norm'.split())
        for ident,r in enumerate(cases,1):
            w=r['start'];s=int(r['dir']);assert s==-1
            u=v=G.start(w);m=tags(w)
            k,l,period=map(int,(r['k'],r['l'],r['return_step']))
            patches=dict(zip([k,l],map(G.patch,r['tweaks'].split())))
            split_seen=split_early=0;split_first=None
            x=y=0j;firstop=firstw=firsttr=None;early=seen=firstcuts=0;f0=ar=None
            for j in range(l+72):
                U,a=observe(u,s,x);V,b=observe(v,s,y,patches.get(j))
                x=a['alpha'];y=b['alpha']
                assert a['E']==b['E']
                if j==l:assert (U,V)==prepared(r)
                masks=[];splits=[]
                for name,o in (('00',a),('11',b)):
                    alpha=o['alpha'];pre=o['alpha_before']
                    split=split_mask(o['I'],m);mask=trigger_mask(o['I'],m);masks.append(mask);splits.append(split)
                    rec=(ident,j,name,o['N_before'],o['N_after'],o['S'],o['J'],o['d'],o['E'],opstr(o['I']),o['eligible_A'],o['W_A1'],f'{split:06x}',f'{mask:06x}',pre.real,pre.imag,alpha.real,alpha.imag)
                    full.writerow(rec);count+=1
                    if ident==1:first.writerow(rec)
                sx=splits[0]^splits[1]
                if 1<=j<=8:split_early|=sx
                if j>=l:split_seen|=sx
                if sx and split_first is None:split_first=j
                xor=masks[0]^masks[1]
                if a['I']==b['I']:assert xor==0
                if 1<=j<=8:early|=xor
                if j>=l:seen|=xor
                if firsttr is None and xor:firsttr=j
                if firstop is None and a['I']!=b['I']:
                    firstop=j;firstcuts=xor;f0=abs(x-y)
                    assert abs(a['d']-b['d'])==1 and abs(f0-math.sin(.5))<1e-10
                if firstw is None and a['W_A1']!=b['W_A1']:firstw=j
                if j==l+period-1:ar=abs(x-y)
                u,v=U,V
            assert firstop==int(r['first_I'])+l and ar>0
            assert firsttr is None or firsttr>=firstop
            ends.append(ar)
            split_stats[('changed' if firstw is not None else 'equal',bool(split_early),bool(split_seen),split_first==firstop)]+=1
            stats[('changed' if firstw is not None else 'equal',bool(early),bool(seen),firsttr==firstop)]+=1
            proj.writerow([ident,w,k,l,firstop,firstw,firsttr,early.bit_count(),seen.bit_count(),firstcuts.bit_count(),f0,ar])
    for file,table in [('gates.csv',stats),('gates_split.csv',split_stats)]:
      with open(ROOT/'results'/file,'w') as f:
        out=csv.writer(f,lineterminator='\n');out.writerow('W_A1 differs_in_steps_2_9 differs_in_72 same_first_time count'.split())
        for t,n in sorted(table.items()):out.writerow([t[0],*map(int,t[1:]),n])
    assert sum(n for k,n in stats.items() if k[0]=='changed')==4948
    ref=list(rows(JW/'bridge'/'field.csv')) if (JW/'bridge'/'field.csv').exists() else []
    if ref:
        assert sum(int(x['cases']) for x in ref)==len(ends)
        for func in (min,max):assert abs(func(ends)-func(float(r['end_separation']) for r in ref))<1e-10
    return dict(records=count,identities=len(cases),return_min=min(ends),return_max=max(ends))
if __name__=='__main__':
    start=time.monotonic()
    if sys.argv[1:] == ['test']:
        n=test_core();assert n==238032
        print(n,'parent steps matched',time.monotonic()-start)
    else:
        metrics=trace()
        (ROOT/'results'/'journal.json').write_text(json.dumps(metrics,indent=2)+'\n')
        print(metrics,time.monotonic()-start)
