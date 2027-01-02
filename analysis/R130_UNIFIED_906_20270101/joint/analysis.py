"""Offline interventions. No state transition imports this module."""
import csv
from itertools import permutations, product
from pathlib import Path
import json
import numpy as np
from .experiment import pathbits
from .joint import ARCS, PAIR
from .q7 import Q7
from . import decompose

QWORDS=['q'+w for w in Q7.words]
RPORT=['c1','c2','c3']
TOL=1e-9


def read(path):
    with open(path,newline='') as f:
        for r in csv.DictReader(f):
            yield {k:(v if k in ('panel','case','growth','shape') else float(v))
                   for k,v in r.items() if v!=''}


def write(path,rows):
    cols=list(dict.fromkeys(k for row in rows for k in row))
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=cols,lineterminator='\n')
        w.writeheader();w.writerows(rows)


def tv(x,y,keys):
    return sum(abs(x[k]-y[k]) for k in keys)/2


def dist(x,y,target):
    if target=='Q':return tv(x,y,QWORDS)
    if target=='R':return tv(x,y,RPORT)
    if x['growth']=='open':return int(x['shape']!=y['shape'])
    return abs(x['distance']-y['distance'])


def contrast(x,y):
    # y minus x
    fields='length c1 c2 c3 port rad q_n q_el q_initial mass max_height contacts distance wet adsorbed anchored new_crystal new_twin twin energy'.split()
    return {**{k:y[k]-x[k] for k in fields if k in x},
            **({'first':y['first']-x['first']} if x.get('first',-1)>0 and y.get('first',-1)>0 else {}),
            **{'diff_'+t:dist(x,y,t) for t in 'RQD'}}


def paths(rows,folder):
    index={(r['growth'],r['sign'],r['step'],r['case'],r['factor']):r for r in rows
           if r['panel']=='send' or (r['panel']=='direct' and r['case']=='base')}
    results=[]
    for g,s in product(('open','closed'),(1,-1)):
        for path in (list(ARCS)+[''.join(p) for p in permutations('RQD')]):
            a,b=path[0],path[-1]
            is_chain=len(path)==3
            if is_chain:
                u,v=pathbits(*path)
                on=u+v; off=(0,u,v)
            else:
                on=1<<ARCS.index(path);off=(0,)
            for j in range(1,10):
                def source(src,n):
                    return index[g,s,j,src,n]
                x=source('base',on);y=source(a,on)
                false=max(dist(source('base',mask),source(a,mask),b) for mask in off)
                target=dist(x,y,b)
                results.append(dict(growth=g,sign=s,path=path,step=j,links=on,
                                    target=target,broken_max=false,
                                    transmitted=int(target>TOL and false<=TOL),**contrast(x,y)))
    if max(r['broken_max'] for r in results)>TOL:raise ArithmeticError('cut path changed the receiver')
    write(folder/'transmission.csv',results)
    quick=[]
    for g,s,p in sorted(set((r['growth'],r['sign'],r['path']) for r in results)):
        z=[r for r in results if (r['growth'],r['sign'],r['path'])==(g,s,p)]
        quick.append(dict(growth=g,sign=s,path=p,first=next((r['step'] for r in z if r['transmitted']),0),
                          peak=max(r['target'] for r in z),final=z[-1]['target'],
                          broken_max=max(r['broken_max'] for r in z),length=z[-1]['length'],
                          mass=z[-1].get('mass'),wet=z[-1].get('wet')))
    write(folder/'paths.csv',quick)
    return dict(pairs=len(quick),detected=sum(r['first']>0 for r in quick),
                broken_max=max(r['broken_max'] for r in results))


def totals(rows,folder):
    blocks={}
    for r in rows:
        k=tuple(r[t] for t in ('panel','case','growth','sign','step'))
        blocks.setdefault(k,{})[r['factor']]=r
    diffs=[];signals=[]
    for (panel,c,g,s,j),z in blocks.items():
        if panel in ('send','words'):continue
        if not (0 in z and len(z)>1):continue
        top=max(z)
        base=dict(panel=panel,case=c,growth=g,sign=s,step=j)
        diffs.append({**base,**contrast(z[0],z[top])})
        if panel=='direct':
            for n,pair in zip(PAIR,('RQ','RD','QD')):
                for mode,lo,hi in [('alone',0,n),('last',63-n,63)]:
                    signals.append(dict(**base,pair=pair,context=mode,**contrast(z[lo],z[hi])))
    write(folder/'effects.csv',diffs)
    if signals:write(folder/'pair_response.csv',signals)


def transfer(folder):
    rows=list(read(folder/'transfer.csv'))
    totals([r for r in rows if r['panel']=='legacy'],folder/'bridge')
    words=[r for r in rows if r['panel']=='words']
    out=[]
    for g,s,j in product(('closed','open'),(1,-1),range(1,10)):
        a=[r for r in words if (r['growth'],r['sign'],r['step'])==(g,s,j)]
        assert len(a)==len({r['case'] for r in a})==35
        ref=next(r for r in a if r['case']=='246')
        row=dict(growth=g,sign=s,step=j)
        for t in 'RD':
            d=[dist(r,ref,t) for r in a]
            row[t+'_changed']=sum(v>TOL for v in d)
            row[t+'_max']=max(d)
        if g=='open':row['geometries']=len({r['shape'] for r in a})
        for metric in ('length','q_el','q_edge','mass','max_height','distance','wet','adsorbed','new_crystal'):
            if metric in a[0]:
                v=[r[metric] for r in a]
                row[metric+'_min']=min(v);row[metric+'_max']=max(v)
        out.append(row)
    write(folder/'words.csv',out)
    return len(rows)


def run(dest):
    d=Path(dest)
    rows=list(read(d/'rays.csv'))
    metrics={}
    for k in ('ring_norm','q_norm'):
        metrics[k+'_maxerr']=max(abs(x[k]-1) for x in rows)
    metrics['ticks']=len(rows)
    metrics['min_abs_read']=min(r['min_read'] for r in rows if 'min_read' in r)
    metrics['paths']=paths(rows,d)
    totals([r for r in rows if r['panel']!='cube'],d)
    if (d/'transfer.csv').exists():
        (d/'bridge').mkdir(exist_ok=True)
        metrics['transfer_ticks']=transfer(d)
    if (d/'sources.csv').exists():metrics['sources']=sources(d)
    if (d/'repeats.csv').exists():metrics['repeats']=repeats(d)
    if (d/'routing.csv').exists():metrics['routing']=routing(d)
    metrics['decomposition']=decompose.run(d)
    slices(d)
    (d/'statistics.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
    return metrics


def sources(folder):
    rows=list(read(folder/'sources.csv'))
    data={(r['growth'],r['sign'],r['case'],r['step'],r['factor']):r for r in rows}
    if len(data)!=len(rows) or len(rows)!=35*4*9*7:raise ValueError("incomplete Q7 follow-up")
    out=[];details=[]
    for g,s in product(('open','closed'),(1,-1)):
        for path,mask,cuts in [('QR',2,(0,)),('QD',16,(0,)),('QRD',6,(0,2,4)),('QDR',24,(0,16,8))]:
            target=path[-1]
            block=[]
            for w in Q7.words:
                diff=[];broken=0.;nerr=0.
                for j in range(1,10):
                    def row(k,f):return data[g,s,k,j,f]
                    def change(f):return dist(row('246',f),row(w,f),target)
                    diff.append(change(mask))
                    broken=max(broken,max(map(change,cuts)))
                    nerr=max(nerr,abs(row(w,0)['q_n']-row('246',0)['q_n']))
                block.append(dict(growth=g,sign=s,path=path,word=w,
                    first=next((k for k,v in enumerate(diff,1) if v>TOL),0),
                    peak=max(diff),final=diff[-1],broken_max=broken,free_n1_max=nerr,
                    mass_change=row(w,mask).get('mass',0)-row('246',mask).get('mass',0) if g=='open' else ''))
            details.extend(block)
            out.append(dict(growth=g,sign=s,path=path,
                     ever=sum(r['first']>0 for r in block),final=sum(r['final']>TOL for r in block),
                     max_peak=max(r['peak'] for r in block),broken_max=max(r['broken_max'] for r in block),
                     lost=' '.join(r['word'] for r in block if not r['first'] and r['word']!='246')))
    if max(z['broken_max'] for z in out)>TOL:raise ArithmeticError("Q7 cut")
    write(folder/'source_paths.csv',out)
    write(folder/'source_details.csv',details)
    return dict(observations=len(rows),broken_max=max(z['broken_max'] for z in out))


def repeats(folder):
    rows=list(read(folder/'repeats.csv'))
    d={(int(r['case']),r['sign'],r['factor']):r for r in rows if r['step']==9}
    if len(rows)!=32*2*5*9 or len(d)!=320:raise ValueError("incomplete feed follow-up")
    out=[]
    for s in (1,-1):
        for low,high in ((0,63),(0,12),(0,48),(15,63)):
            lo=[d[i,s,low] for i in range(32)]
            hi=[d[i,s,high] for i in range(32)]
            def censored(z):
                return 73 if z['first']<0 else z['first']
            for metric,fn in [('mass',lambda z:z['mass']),('first_or_73',censored)]:
                delta=np.array([fn(y)-fn(x) for x,y in zip(lo,hi)])
                out.append(dict(sign=s,low=low,high=high,metric=metric,
                     minus=int((delta<0).sum()),equal=int((delta==0).sum()),plus=int((delta>0).sum()),
                     mean=np.mean(delta),median=np.median(delta),low_value=min(delta),high_value=max(delta),
                     missing_low=sum(z['first']<0 for z in lo),missing_high=sum(z['first']<0 for z in hi),
                     geometries_changed=sum(x['shape']!=y['shape'] for x,y in zip(lo,hi))))
    for s in (1,-1):
        for i in range(32):
            for m in (0,48):
                if d[i,s,m]['shape']!=d[i,-s,m]['shape']:raise ArithmeticError("open sign control")
    write(folder/'repeat_stats.csv',out)
    return dict(observations=len(rows),matched_feeds=32)


def routing(folder):
    rows=list(read(folder/'routing.csv'))
    data={(r['panel'],r['sign'],r['case'],r['step'],r['factor'],r['repeat']):r for r in rows}
    if len(data)!=len(rows) or len(rows)!=710*9:raise ValueError("incomplete routing follow-up")
    out=[];site=[]
    for s in (1,-1):
        for i in range(32):
            def diff(f,j):
                a,b=(data['route',s,w,j,f,i] for w in ('246','135'))
                return dist(a,b,'D'),b['mass']-a['mass']
            broken=max(diff(f,j)[0] for f in (0,2,4) for j in range(1,10))
            if broken:raise ArithmeticError("cut routing path")
            d=dict(sign=s,repeat=i,broken_max=broken)
            for name,f in (('direct',16),('via_ring',6)):
                d[name+'_first']=next((j for j in range(1,10) if diff(f,j)[0]),0)
                d[name+'_shape'],d[name+'_mass']=diff(f,9)
            out.append(d)
        for w in Q7.words:
            def at(j):return dist(data['site',s,w,j,6,0],data['site',s,'246',j,6,0],'D')
            site.append(dict(sign=s,word=w,changed_input=int('2' not in w),
                   first=next((j for j in range(1,10) if at(j)),0),final=at(9)))
    write(folder/'routing_effects.csv',out)
    write(folder/'routing_site2.csv',site)
    return dict(observations=len(rows),broken_max=max(z['broken_max'] for z in out))


def slices(folder):
    """Small tables for review in the repository. No scientific filters."""
    import gzip
    for name in ('orders','shapley','mobius'):
        if name=='mobius':f=gzip.open(folder/'mobius.csv.gz','rt')
        else:f=(folder/(name+'.csv')).open()
        with f:
            rows=[r for r in csv.DictReader(f) if r['panel'] in ('direct','direct_pairs','bands')
                  and r['case'] in ('base','joint') and r['step']=='9'
                  and (name=='mobius' or r['metric'] in ('length','q_n','c3','mass','wet','first_or_73'))]
        write(folder/(name+'_9.csv'),rows)
    with (folder/'effects.csv').open() as f:
        rows=[r for r in csv.DictReader(f) if float(r['step'])==(4 if r['case'] in ('mean','tensor') else 9)]
    write(folder/'effects_final.csv',rows)
    with (folder/'rays.csv').open() as f:
        rows=[r for r in csv.DictReader(f) if r['panel']=='direct' and r['step']=='9'
              and r['factor'] in ('0','63')]
    write(folder/'direct_final.csv',rows)
