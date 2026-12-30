"""Persistence, exact history equivalence and mesh stability. Python standard library."""
from pathlib import Path
import sys, csv
from collections import Counter, defaultdict
from itertools import groupby,product
HERE=Path(__file__).resolve().parent
SRC=HERE.parent/'traces'
sys.path.insert(0,str(SRC/'loop'))
import dense
dense.law='G'
RATES=(1024,2048)
SEEDS=range(90731,90747)
LONG=((90734,1),(90738,-1),(90745,1))

def rows(path):
    with path.open() as f:return list(csv.DictReader(f))

def save(folder,name,fields,data):
    with (folder/(name+'.csv')).open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(fields.split())
        w.writerows(data)

def necklace(w):
    # No marker is retained, orientation is retained.
    return min(w[k:]+w[:k] for k in range(len(w)))

def signed_step(z,s,swap):
    # Replay archived decisions using the exact old G. Retain labels only to verify
    # the printed word and the admissibility of each archived exchange.
    if s==1:pre,z=dense.step(z,s)
    j=next(i for i,(_,a,_) in enumerate(z) if a==0)
    m,a,b=z[j]
    u=m&5
    v=(m&10)>>1
    active=b is not None and u!=v
    if swap:
        assert active
        z=z[:];z[j]=(2*u+v,a,b)
    if s==-1:pre,z=dense.step(z,s)
    i=next(i for i,(_,_,b) in enumerate(z) if b==0)
    tagged=tuple(z[i:]+z[:i])
    w=''.join(format(m,'X')for m,a,b in tagged)
    return z,tagged,w,int(active)

def replay(records,s,read,fork):
    z=dense.parse('014528A')
    trace=defaultdict(list)
    for k,r in enumerate(records,1):
        assert int(r['k'])==k
        active,swap=int(r['active']),int(r['swap'])
        assert swap==int(active and (read or k<=fork) and float(r['radial_test'])<0)
        z,tagged,w,hit=signed_step(z,s,swap)
        assert w==r['word'] and len(w)==int(r['length']) and hit==active
        # The low four bits encode two colors for the A and B ports.
        ports=''.join(str(bool(m&5)+2*bool(m&10)) for m,_,_ in tagged)
        counts=''.join(str(int(a is not None)+int(b is not None))for _,a,b in tagged)
        busy=''.join(str(int(m!=0)) for m,_,_ in tagged)
        for key,v in [('tagged',tagged),('word_B0',w),('word',necklace(w)),
                      ('ports_B0',ports),('ports',necklace(ports)),('counts',necklace(counts)),
                      ('busy',necklace(busy)),('length',len(w)),('exchange',swap),('contact',(active,swap))]:
            trace[key].append(v)
    assert next(i+1 for i,(a,b) in enumerate(trace['contact']) if a)==fork
    return {k:tuple(v) for k,v in trace.items()}

def first(mask):
    return next((k for k,x in enumerate(mask,1)if x),0)

def diff(x,y):
    return [int(a!=b) for a,b in zip(x,y,strict=True)]

def mask_stats(mask):
    h=len(mask)
    k=first(mask)
    if not k:return [0,0,0,0,0,0,0,0,0,0,'']
    runs=[sum(group)for x,group in groupby(mask)if x]
    last=h-mask[::-1].index(1)
    reunion=k+runs[0]
    return [k,last,sum(mask),len(runs),runs[0],max(runs),last==h and runs[-1] or 0,
            reunion if reunion<=h else 0,mask[-1],h-k,int(len(runs)==1 and last==h)]

def collect(source,rate,horizon):
    x=defaultdict(list)
    if horizon==16:
        for seed in SEEDS:
            for r in rows(SRC/'trials'/str(rate)/f'paths_{seed}.csv'):
                assert int(r['seed'])==seed
                x[seed,int(r['sign']),int(r['future_read']),int(r['keep'])].append(r)
    else:
        for r in rows(source/'extended.csv'):
            if int(r['rate'])==rate:
                x[int(r['seed']),int(r['sign']),int(r['future_read']),int(r['keep'])].append(r)
    return x

def membership(seed,s,w,l):
    tags=['all']
    if w:tags+=['word']
    if l:tags+=['length']
    if w and not l:tags+=['word_only']
    if (s,w,l)==(-1,6,8):tags+=['reverse_6_8']
    if (s,w,l)==(1,9,12):tags+=['forward_9_12']
    return tags

def signatures(groups,out):
    classes=[]
    prefix=[]
    for (rate,s,group,key),items in sorted(groups.items()):
        for order in ('ordered','unordered'):
            for k in range(1,17):
                by=defaultdict(list)
                for seed,a,b in items:
                    t=(a[:k],b[:k])
                    sig=t if order=='ordered' else frozenset(t)
                    by[sig].append(seed)
                prefix.append([rate,s,group,key,order,k,len(items),len(by)])
                if k==16:
                    for n,ids in enumerate(by.values(),1):
                        classes.append([rate,s,group,key,order,n,len(ids),' '.join(map(str,sorted(ids)))])
    save(out,'classes','rate sign subset measure order class_id members seeds',classes)
    save(out,'prefixes','rate sign subset measure order k members classes',prefix)

def stability(source,out):
    d=defaultdict(list);records=defaultdict(list)
    for r in rows(source/'drift.csv'):
        d[tuple(int(r[k])for k in ('seed','sign','future_read','keep'))].append(r)
    for r in rows(source/'extended.csv'):
        key=tuple(int(r[k])for k in ('seed','sign','future_read','keep'))
        records[key,int(r['rate'])].append(r)
    summary=[]
    assert len(d)==12
    for key,g in sorted(d.items()):
        assert len(g)==64
        changes=[first([int(r[v+'_diff']) for r in g]) for v in ('active','swap','word','length')]
        stop=min([n for n in changes if n]+[65])-1
        summary.append([*key,*changes,stop,*[max(float(r[v])for r in g)for v in ('rms_x','rms_v','max_x','max_v')],
                        *[max(float(r[v]) for r in g[:stop]) for v in ('rms_x','rms_v')],
                        *[min(abs(float(r['radial_test']))for r in records[key,rate] if int(r['active']))for rate in RATES],
                        *[max(float(r['rel_energy_error'])for r in records[key,rate])for rate in RATES]])
    save(out,'stability','seed sign future_read keep first_active_diff first_swap_diff first_word_diff first_length_diff common_until max_rms_x max_rms_v max_x max_v common_rms_x common_rms_v min_active_d1024 min_active_d2048 max_energy1024 max_energy2048',summary)
    return {tuple(r[:4]):r[8] for r in summary}

def main(source,out):
    assert __debug__
    out.mkdir(exist_ok=True,parents=True)
    common=stability(source,out)
    groups=defaultdict(list)
    stats=[];series=[];timing=[]
    archived={}
    for h,rate in product((16,64),RATES):
        raw=collect(source,rate,h)
        trials=list(product(SEEDS,(1,-1)))if h==16 else LONG
        assert len(raw)==len(trials)*4
        for seed,s in trials:
            control=next(r for r in rows(SRC/'trials'/str(rate)/f'{seed}.csv') if int(r['sign'])==s)
            fork=int(control['fork'])
            assert fork==(2 if s>0 else 4)
            for read in (1,0):
                arms=[]
                for keep in (1,0):
                    key=(seed,s,read,keep)
                    assert len(raw[key])==h
                    a=replay(raw[key],s,read,fork)
                    if h==16:
                        if rate==1024:archived[key]=a
                        else:assert archived[key]==a
                    else:assert {m:t[:16]for m,t in a.items()}==archived[key]
                    arms.append(a)
                a,b=arms
                flags={k:diff(a[k],b[k])for k in a}
                if not read:assert all(not any(t) for t in flags.values())
                assert flags['word']==flags['word_B0']==flags['tagged']
                assert flags['ports']==flags['ports_B0']==flags['counts']==flags['busy']
                assert all(l<=g<=w for l,g,w in zip(flags['length'],flags['ports'],flags['word']))
                kw,kl=first(flags['word_B0']),first(flags['length'])
                if h==16 and read:
                    assert kw==int(control['first_word']or 0)and kl==int(control['first_length']or 0)
                    for subset in membership(seed,s,kw,kl):
                        for m in a:
                            groups[rate,s,subset,m].append((seed,a[m],b[m]))
                base=[rate,h,seed,s,read]
                limit=h if h==16 else min(common[seed,s,read,keep]for keep in (1,0))
                timing.append([*base,fork,*[first(t)for t in flags.values()],limit])
                for m,mask in flags.items():
                    stats.append([*base,m,h,*mask_stats(mask)])
                    if limit<h:stats.append([*base,m,limit,*mask_stats(mask[:limit])])
                for i in range(h):
                    series.append([*base,i+1,int(i<limit),*[v[i] for v in flags.values()],
                                   *[arm[m][i]for arm in (a,b)for m in ('word_B0','word','ports','length','exchange')]])
    signatures(groups,out)
    base='rate horizon seed sign future_read '
    names=' '.join(flags)
    save(out,'slices',base+'k prefix_agrees '+names+' keep_B0 keep_word keep_ports keep_length keep_swap erase_B0 erase_word erase_ports erase_length erase_swap',series)
    save(out,'times',base+'fork '+names+' common_until',timing)
    save(out,'persistence',base+'measure stop first last distinct runs first_run longest suffix first_reunion endpoint followup uninterrupted',stats)
    aggregation=defaultdict(list)
    for rate,h,seed,s,read,m,stop,*r in stats:
        if stop!=h:continue
        for key in (s,'*'):aggregation[rate,h,key,read,m].append(r)
    summary=[]
    for group,rs in aggregation.items():
        hits=[r for r in rs if r[0]]
        summary.append([*group,len(rs),len(hits),sum(bool(r[7])for r in hits),sum(r[8]for r in hits),
                        sum(r[10]for r in hits),sum(r[9]>0 for r in hits),sum(r[10] and r[9]>0 for r in hits),
                        sum(r[2]for r in hits),sum(1+r[9]for r in hits)])
    save(out,'summary','rate horizon sign future_read measure pairs ever reunited endpoint uninterrupted with_followup uninterrupted_with_followup distinct_slices since_first',summary)
    print('All archived records, no-read controls and extended prefixes verified.')
if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]))
