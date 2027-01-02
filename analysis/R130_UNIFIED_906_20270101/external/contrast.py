"""Post-hoc certificate of the B20 minus 328 dose law in the finite 11-switch panel."""
from collections import Counter
import csv
import json
import math
from pathlib import Path
import sys


def check(directory):
    directory = Path(directory)
    with (directory/'bbn_cuts.csv').open() as f:
        probes = {}
        for r in csv.DictReader(f):
            key = r['word'], int(r['sign']), r['ref'], int(r['mask']), int(r['cut']), r['target']
            if key in probes:
                raise ValueError(f'Duplicate probe {key}')
            probes[key] = (float(r['p']), int(r['dE']), float(r['Ebar']))
    if len(probes) != 2 * 2 * 2 * 512 * 24 * 2:
        raise ValueError('Full expanded probe ledger required')
    refs = ('fixed','matched')
    # Coordinates are V,Q,m,r,D,W,R,F,I,M,H, from low to high.
    # This empirical support was identified after generating the complete cube.
    amplitudes = {'fixed':(2,1,21/16,1), 'matched':(0,-1,-11/16,-1)}
    required = 4+8+16+256
    def eligible(w,s,m):
        return w=='B' and s==-1 and (m & required)==required

    def predicted(w,s,prot,m):
        if not eligible(w,s,m):
            return 0.
        return amplitudes[prot][m & 3] * (0.5 if m & 512 else 1.)

    err = Counter()
    def verify(identifier,delta,tolerance):
        if not math.isfinite(delta) or abs(delta)>tolerance:
            raise ArithmeticError((identifier,delta,tolerance))
        err[identifier] = max(err[identifier],abs(delta))
    for w,s,prot,m,i,lo in probes:
        if lo != '328':
            continue
        p0,de,x0 = probes[w,s,prot,m,i,'328']
        p1,other,x1 = probes[w,s,prot,m,i,'B20']
        if de!=other:
            raise ValueError('Change of QD preparation between controls')
        dp = 0.
        if eligible(w,s,m):
            if prot=='fixed' and i==0:
                dp = -1/4
            if (m & 1) and i in (2,3,4,21,22,23):
                dp = -1/8
            if (m & 3)==2:
                if i in (2,21,22,23):
                    dp = -1/16
                elif i in (3,4):
                    dp = -1/32
                elif i==5:
                    dp = -3/128
        verify('delta_p',p1-p0-dp,1e-10)
        verify('delta_Ebar',x1-x0-de*dp,1e-10)

    data = {}
    with (directory/'bbn11_absolute.csv').open() as f:
        for r in csv.DictReader(f):
            key = r['word'],int(r['sign']),r['ref'],int(r['mask']),int(r['q']),r['target']
            if key in data:
                raise ValueError(f'Duplicate network row {key}')
            data[key] = float(r['units']),float(r['D5'])
    if len(data)!=2*2*2*2048*2*2:
        raise ValueError('Full network ledger required')
    hits = Counter()
    extremes = {}
    sensitivity = {}
    for w,s,prot,m,q,lo in data:
        if lo != '328':
            continue
        u0,y0 = data[w,s,prot,m,q,'328']
        u1,y1 = data[w,s,prot,m,q,'B20']
        delta = predicted(w,s,prot,m)
        verify('delta_units',u1-u0-delta,1e-10)
        d = 1e6*math.log(y1/y0)
        if delta:
            if d*delta<=0 or abs(d)<=1e-6:
                raise ValueError('D/H sign failed')
            name = f'{prot}_{q}'
            hits[name] += 1
            if m==2047:
                extremes[name] = d
        else:
            verify('null_D',d,1e-6)
        k = w,s,prot,m & ~(32+64+128),q
        verify('spread_over_WRF',d-sensitivity.setdefault(k,d),1e-6)
    if any(hits[f'{prot}_{q}']!=n for prot,n in zip(refs,(128,96)) for q in (1600,3200)):
        raise ValueError('Unexpected support')
    for s,units in ((1,636),(-1,644)):
        for prot in refs:
            for lo in ('328','B20'):
                p = [probes['B',s,prot,0,i,lo][0] for i in range(24)]
                expected = ([.5]*2+[.75]*4+[1.]*18) if prot=='fixed' else [0.]*24
                for a,b in zip(sorted(p),expected):
                    verify('no_I_histogram',a-b,1e-10)
                for q in (1600,3200):
                    verify('no_IMH_dose',data['B',s,prot,0,q,lo][0]-(units if prot=='fixed' else 640),1e-10)
    return dict(cut_pairs=len(probes)//2,network_pairs=len(data)//2,nonzero=hits,
                full_log_ppm=extremes,max_abs=err)


if __name__=='__main__':
    print(json.dumps(check(sys.argv[1]),indent=2,sort_keys=True))
