"""Prespecified ablations. The observers can only receive completed states."""
import csv
from concurrent.futures import ProcessPoolExecutor
from itertools import product, permutations
from multiprocessing import get_context
from pathlib import Path
import json
import numpy as np
from .joint import Joint, ARCS, PAIR, seven
from . import druse
from .growth import Growth

BOTH=('closed','open')
BASE=dict(upper='221',lower='328',word='246')
SECOND=dict(upper='906',lower='20B',word='135')
FLIPS={'R':dict(upper='300'),'Q':dict(word='357'),'D':dict(bath=1,repeat=1)}
def pairbits(n):
    return sum(k for j,k in enumerate(PAIR) if n>>j&1)

def pathbits(a,b,c):
    return 1<<ARCS.index(a+b),1<<ARCS.index(b+c)

def design():
    for g,s in product(BOTH,(1,-1)):
        for case,prep in [('base',BASE),('second',SECOND)]:
            for n in range(64):
                yield ('direct',case,g,s,n,9,{**prep,'links':n})
        for a,p in FLIPS.items():
            masks={0,63}
            for x,y,z in permutations('RQD'):
                if x==a:
                    u,v=pathbits(x,y,z)
                    masks.update([u,v,u+v])
            for n in sorted(masks):
                yield ('send',a,g,s,n,9,{**BASE,**p,'links':n})
        choices=dict(half=dict(k=.25),negative=dict(k=-.5),radius1=dict(radius=1),
                     radius3=dict(radius=3),site2=dict(site=1),other=dict(bath=1,repeat=1))
        if g=='closed':
            choices.update(fine=dict(h=.001),large=dict(gas=1450),
                           grown=dict(preformed=True),grown1=dict(preformed=True,h=.001),
                           grown05=dict(preformed=True,h=.0005))
        else:
            choices.update(close=dict(spacing=1),order=dict(order='same'))
            for case,links in [('joint',63),('isolated',48)]:
                for n in range(8):
                    yield ('bands',case,g,s,n,9,{**BASE,'links':links,'channels':n})
        for case,p in choices.items():
            for n in range(8):
                yield ('pairs',case,g,s,n,9,{**BASE,**p,'links':pairbits(n)})
        for case in ('mean','tensor'):
            for n in range(8):
                yield ('pairs',case,g,s,n,4,{**BASE,'links':pairbits(n),'tensor':case=='tensor','radius':1})
        for n in (0,63):
            yield ('audit','rate',g,s,n,9,{**BASE,'links':n,'rate':2048})
            yield ('audit','radius4',g,s,n,9,{**BASE,'links':n,'radius':4})

def cube():
    for g,s in product(BOTH,(1,-1)):
        for n in range(4096):
            yield ('cube','joint',g,s,n,6,{**BASE,'radius':1,'mask':n&511,'links':pairbits(n>>9)})

def run_case(t):
    panel,case,g,s,factor,N,params=t
    m=Joint(growth=g,**params)
    rows=[];packets=[];thin=panel=='cube'
    try:
        for i in range(1,N+1):
            m.tick(s)
            if thin and i<N:continue
            base=dict(panel=panel,case=case,growth=g,sign=s,step=i,factor=factor)
            row={**base,**m.observe(not thin)}
            row['min_read']=m.R.min_read if np.isfinite(m.R.min_read) else ''
            rows.append(row)
            if not thin and m.open:
                for d,q,l in m.pulse_log:
                    packets.append({**base,'packet':d['step'],**{k:v for k,v in d.items() if k!='step' and type(v)==int},
                                    **{'q'+str(j):v for j,v in enumerate(q)},**{'L'+str(j):v for j,v in enumerate(l)}})
        return rows,packets
    finally:
        m.close()

def save(path,rows):
    cols=list(dict.fromkeys(k for row in rows for k in row))
    with open(path,'w',newline='') as f:
        c=csv.DictWriter(f,fieldnames=cols,lineterminator='\n')
        c.writeheader();c.writerows(rows)

def simulate(dest,jobs=4,part='both'):
    dest=Path(dest);dest.mkdir(exist_ok=True,parents=True)
    # Compile native operators only once before forking on Linux.
    seven(1);druse._lib();Growth().close()
    tasks=list(design() if part=='main' else cube() if part=='cube' else [*design(),*cube()])
    print('cases',len(tasks),flush=True)
    (dest/(part+'_design.json')).write_text(json.dumps(tasks,separators=(',',':'))+'\n')
    obs=[];records=[]
    with ProcessPoolExecutor(max_workers=jobs,mp_context=get_context('fork')) as pool:
        for j,(r,p) in enumerate(pool.map(run_case,tasks,chunksize=4 if part!='cube' else 16),1):
            obs.extend(r);records.extend(p)
            if j%128==0:print(part,j,len(tasks),flush=True)
    save(dest/(part+'_rays.csv'),obs)
    if records:save(dest/'packets.csv',records)
    if part=='both':save(dest/'rays.csv',obs)
    print(part,len(obs),'ticks saved',flush=True)

def combine(dest):
    rows=[]
    for part in ('main','cube'):
        with (Path(dest)/(part+'_rays.csv')).open() as f:rows.extend(csv.DictReader(f))
    save(Path(dest)/'rays.csv',rows)

def transfer(dest,jobs=4):
    from ..kernel import WORDS
    from .q7 import Q7
    dest=Path(dest)
    dest.mkdir(exist_ok=True,parents=True)
    tasks=[]
    for g,s in product(BOTH,(1,-1)):
        for top,lo,links in product('AB',('328','B20'),(0,63)):
            tasks.append(('legacy',top+lo,g,s,links,9,dict(upper=WORDS[top],lower=lo,links=links)))
        for word in Q7.words:
            tasks.append(('words',word,g,s,63,9,dict(upper='300',lower='328',word=word)))
    (dest/'transfer_design.json').write_text(json.dumps(tasks,separators=(',',':'))+'\n')
    seven(1);druse._lib();Growth().close()
    obs=[];records=[]
    with ProcessPoolExecutor(max_workers=jobs,mp_context=get_context('fork')) as pool:
        for j,(r,p) in enumerate(pool.map(run_case,tasks),1):
            obs.extend(r);records.extend(p)
            if j%20==0:print('transfer',j,len(tasks),flush=True)
    save(dest/'transfer.csv',obs)
    save(dest/'transfer_packets.csv',records)


def sources(dest,jobs=4):
    """Follow-up after a null result for 246 -> 357 in isolated Q-outgoing paths."""
    from .q7 import Q7
    dest=Path(dest)
    dest.mkdir(exist_ok=True,parents=True)
    tasks=[]
    for g,s in product(BOTH,(1,-1)):
        for w in Q7.words:
            for n in (0,2,4,8,16,6,24):
                tasks.append(('source',w,g,s,n,9,{**BASE,'word':w,'links':n}))
    (dest/'sources_design.json').write_text(json.dumps(tasks,separators=(',',':'))+'\n')
    seven(1);druse._lib();Growth().close()
    obs=[]
    with ProcessPoolExecutor(max_workers=jobs,mp_context=get_context('fork')) as pool:
        for j,(r,p) in enumerate(pool.map(run_case,tasks,chunksize=4),1):
            obs.extend(r)
            if j%100==0:print('sources',j,len(tasks),flush=True)
    save(dest/'sources.csv',obs)


def repeats(dest,jobs=4):
    """Exploratory paired feeds after observing sensitivity of open masses."""
    dest=Path(dest)
    dest.mkdir(exist_ok=True,parents=True)
    tasks=[('repeat',str(b),'open',s,n,9,{**BASE,'repeat':b,'links':n})
           for b,s,n in product(range(32),(1,-1),(0,12,15,48,63))]
    (dest/'repeats_design.json').write_text(json.dumps(tasks,separators=(',',':'))+'\n')
    seven(1);druse._lib();Growth().close()
    obs=[]
    with ProcessPoolExecutor(max_workers=jobs,mp_context=get_context('fork')) as pool:
        for j,(r,p) in enumerate(pool.map(run_case,tasks,chunksize=4),1):
            obs.extend(r)
            if j%40==0:print('repeats',j,len(tasks),flush=True)
    save(dest/'repeats.csv',obs)


def routing(dest,jobs=4):
    """Check the selected 135 vs 246 example across feeds and move the coupled site."""
    from .q7 import Q7
    dest=Path(dest)
    dest.mkdir(exist_ok=True,parents=True)
    tasks=[('route',w,'open',s,n,9,{**BASE,'word':w,'repeat':b,'links':n})
           for b,s,w,n in product(range(32),(1,-1),('246','135'),(0,2,4,6,16))]
    tasks.extend(('site',w,'open',s,6,9,{**BASE,'word':w,'site':1,'links':6})
                 for s,w in product((1,-1),Q7.words))
    (dest/'routing_design.json').write_text(json.dumps(tasks,separators=(',',':'))+'\n')
    seven(1);druse._lib();Growth().close()
    obs=[]
    with ProcessPoolExecutor(max_workers=jobs,mp_context=get_context('fork')) as pool:
        for j,(task,(r,p)) in enumerate(zip(tasks,pool.map(run_case,tasks,chunksize=4),strict=True),1):
            obs.extend(dict(**row,repeat=task[-1].get('repeat',0)) for row in r)
            if j%100==0:print('routing',j,len(tasks),flush=True)
    save(dest/'routing.csv',obs)
