"""Rebuild the two-ray response checks from the installed Joint, including failures."""
import csv
from itertools import product
from pathlib import Path
import numpy as np
from .study import record, analyse, write, WORDS
from .identity import fingerprint
from .geometry import admission


def cases():
    common = dict(upper='221', lower='813', growth='closed', site=0, mask=511,
                  k=.5, radius=2, bath=0, h=.002)
    settings = {'base': {}, 'V_base':dict(reverse_d=True),
                'u284':dict(upper='284'),'u8A1':dict(upper='8A1'),
                'no_qd':dict(k_qd=0.),'no_rd':dict(k_rd=0.),
                'no_rq':dict(k_rq=0.),'zero':dict(k_qd=0.,k_rd=0.,k_rq=0.),
                'combined1':dict(upper='284',site=2,bath=2,k_rq=.25,k_rd=.75,k_qd=.5),
                'combined2':dict(upper='8A1',site=5,bath=4,k_rq=.75,k_rd=.5,k_qd=.25),
                'combined3':dict(upper='A25',site=3,bath=1,k_rq=.5,k_rd=.25,k_qd=.75),
                'combined4':dict(upper='A84',site=6,bath=3,k_rq=.75,k_rd=.25,k_qd=.5)}
    settings.update({'site'+str(i+1):dict(site=i) for i in range(1,7)})
    settings.update({'gas'+str(i):dict(bath=i) for i in range(1,6)})
    settings.update(k025=dict(k=.25),k1=dict(k=1.),r1=dict(radius=1),r3=dict(radius=3),
                    h1=dict(h=.001),h05=dict(h=.0005))
    for a,b,c in product('28A','28A','145'):
        if a+b+c!='221':
            settings['u'+a+b+c]=dict(upper=a+b+c)
    for name,p in settings.items():
        yield name,dict(params={**common,**p})
    for sign in (-1,1):
        for system in ('Q','D'):
            yield system+str(8*sign),dict(params=common, **{system.lower()+'_wait':8*sign})


def _case(task):
    name,kwargs,root,raw=task
    data=record(**kwargs)
    native=analyse(data)
    fixed=analyse(data,reader='221') if kwargs['params']['upper']!='221' else native
    if raw:
        write(root/(name+'.json'),data)
    return name,native,fixed,data['experiment']


def _runs(tasks,jobs):
    if jobs==1:
        yield from map(_case,tasks)
    else:
        from multiprocessing import get_context
        from .joint import Joint
        # Compile shared C++ libraries once. Workers own separate physical states.
        warm=Joint(lower='813')
        try:
            warm.tick(1)
        finally:
            warm.close()
        with get_context('fork').Pool(jobs) as pool:
            yield from pool.imap(_case,tasks,chunksize=1)


def rebuild(out, raw=False, quick=False, jobs=1, validation=False):
    if jobs<1 or (quick and validation):
        raise ValueError('positive jobs and one rebuild mode required')
    root=Path(out)
    root.mkdir(exist_ok=False, parents=True)
    records=[]
    tasks=[]
    for name,kwargs in cases():
        if quick and name not in ('base','u284','V_base','combined1','zero'):
            continue
        if validation and not (name in ('base','V_base','u284','u8A1','zero','Q8','Q-8','D8','D-8')
                               or name.startswith(('no_', 'combined'))):
            continue
        tasks.append((name,kwargs,root,raw))
    for name,native,fixed,uid in _runs(tasks,jobs):
        for s in ('-1','1'):
            a=native['rays'][s]
            b=fixed['rays'][s]
            rank=a['ranks']['I']
            ref=b['ranks']['I']
            if name in ('zero','no_qd') and any(abs(r['I'])>1e-9 for r in a['effects'].values()):
                raise ArithmeticError('null control failed')
            records.append(dict(case=name, sign=s, pairs=rank['pairs'], inverse=rank['inverse'],
                status=rank['status'], gap=rank['gap'], reverse=rank['reverse'],
                ref_pairs=ref['pairs'], ref_inverse=ref['inverse'], ref_status=ref['status'],
                ref_gap=ref['gap'], ref_reverse=ref['reverse'], error=a['error'], max_edge=a['max_edge'],
                via_D=a['ranks']['via_D']['pairs'], via_Q=a['ranks']['via_Q']['pairs'],
                read=a['ranks']['read']['pairs'], experiment=uid))
        with (root/'weights.csv').open('a',newline='') as stream:
            out_csv=csv.writer(stream)
            if name=='base':
                out_csv.writerow(['case','sign','word','W10','W15','W58','W63','I','via_Q','via_D','read','I221'])
            for s in ('-1','1'):
                for word in WORDS:
                    r=native['rays'][s]['effects'][word]
                    out_csv.writerow([name,s,word,*r['measured'],r['I'],r['via_Q'],r['via_D'],r['read'],
                                      fixed['rays'][s]['effects'][word]['I']])
        print(name, [(r['pairs'],r['ref_pairs']) for r in records[-2:]],flush=True)
    with (root/'ranks.csv').open('x',newline='') as stream:
        w=csv.DictWriter(stream, fieldnames=records[0])
        w.writeheader()
        w.writerows(records)
    write(root/'run.json',dict(fingerprint=fingerprint(), words=WORDS, cases=len(records)//2,
          trajectories=len(records)*4*len(WORDS), raw=raw, quick=quick, validation=validation,
          admission={low:admission('221',low) for low in ('228','308','813','328')}))
