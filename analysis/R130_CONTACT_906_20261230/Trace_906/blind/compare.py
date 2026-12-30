"""Join results after both processes have terminated. No dynamics here."""
import csv
import json
import sys
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
BOX=4*4**(1/3)
DISCRETE='word length splits merges active B write swap'.split()
OTHER='radial_test radius cut_gap impulse_error kinetic_error share energy momentum'.split()

def canon(z):
    i=next(j for j,(_,_,b) in enumerate(z) if b==0)
    return z[i:]+z[:i]

def error(target,actual):
    za,xa,va,_=target
    zb,xb,vb,_=actual
    dx=np.array(xa)-np.array(xb)
    dv=np.array(va)-np.array(vb)
    return (int(canon(za)==canon(zb)), float(np.max(abs(dx-BOX*np.rint(dx/BOX)))),
            float(np.max(abs(dv))))

def output(name,rows):
    with (HERE/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def main(held,back):
    archive={}
    for name in sorted((HERE.parent/'old'/'data').glob('9060?_*.csv')):
        with name.open() as f:
            for r in csv.DictReader(f):
                key=int(r['seed']),int(r['sign']),r['start'],r['mode'],r['path'],int(r['k'])
                assert key not in archive
                archive[key]=r
    assert len(archive)==1024
    rows=[]
    with open(held) as ref,open(back) as ret:
        for request,response in zip(ref,ret,strict=True):
            block=json.loads(request)
            seed,s,start,mode=(block[k] for k in ('seed','sign','start','mode'))
            out=block['states']
            rev=json.loads(response)
            assert len(out)==17 and len(rev)==16
            for k in range(1,17):
                tau=16-k
                tags,dx,dv=error(out[tau],rev[k-1])
                result=dict(seed=seed,sign=s,start=start,mode=mode,return_k=k,t=s*tau,
                            tags=tags,dx=dx,dv=dv)
                for leg,state,t in [('out',out[k],s*k),('back',rev[k-1],s*tau)]:
                    r=archive.pop((seed,s,start,mode,leg,k))
                    assert t==int(r['t'])
                    values=state[3]
                    assert len(values)==len(DISCRETE)+len(OTHER)
                    result[leg+'_match']=int(all(str(val)==r[key]
                        for key,val in zip(DISCRETE,values)))
                    result[leg+'_max_abs']=max(abs(float(r[key])-val)
                        for key,val in zip(OTHER,values[len(DISCRETE):],strict=True))
                    if leg=='back':
                        assert int(r['echo_tags'])==tags
                        result['old_echo_gap']=max(abs(dx-float(r['echo_dx'])),
                                                   abs(dv-float(r['echo_dv'])))
                rows.append(result)
    assert not archive and len(rows)==512
    rows.sort(key=lambda r:tuple(r[k] for k in ('seed','sign','start','mode','return_k')))
    summary=[]
    for mode in ('free','write','read','both','all'):
        part=[r for r in rows if mode=='all' or r['mode']==mode]
        n=len(part)
        assert n==(512 if mode=='all' else 128)
        total=dict(mode=mode,blocks=n//16,slices=n,tags=sum(r['tags'] for r in part),
                   old_out=sum(r['out_match'] for r in part),old_back=sum(r['back_match'] for r in part))
        for field in ('dx','dv','out_max_abs','back_max_abs','old_echo_gap'):
            total['max_'+field]=max(r[field] for r in part)
        summary.append(total)
        print(total,flush=True)
    output('slices.csv',rows)
    output('summary.csv',summary)
    for r in rows:
        assert r['tags']==r['out_match']==r['back_match']==1
        assert max(r[k] for k in ('dx','dv','out_max_abs','back_max_abs','old_echo_gap'))<1e-9

if __name__=='__main__':
    assert __debug__
    main(*sys.argv[1:])
