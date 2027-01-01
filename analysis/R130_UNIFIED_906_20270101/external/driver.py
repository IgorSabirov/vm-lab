"""Recompute the signed open detector and the R131 network from a new ring ledger."""
import hashlib
import itertools
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

# The working directory holds only sources previously checked against sources.json.
sys.path.insert(0, str(Path.cwd()))
import engine
import escape
from arrighi_open_escape import WORDS
from attribution import analyse, save, audit, bound


def projection(m):
    """Parts VQDWRFMH to VQmrDWRFIMH. D switches m,r,D together and I is on."""
    return (m & 3) | (28 if m & 4 else 0) | ((m & 56) << 2) | 256 | ((m & 192) << 3)


def ledger(path, expanded):
    cols = ['word', 'sign', 'lower', 'cut', 'j', 'trigger', 'norm']
    cols += ['mask'] if expanded else ['vq', 'wr', 'field']
    x = pd.read_csv(path, dtype={'lower':str}, usecols=cols, float_precision='round_trip')
    bound('norm_' + path.stem, x.norm - 1., 1e-10)
    if not expanded:
        for name, hi in [('wr', 4), ('vq', 4), ('field', 2)]:
            assert x[name].isin(range(hi)).all()
        x['mask'] = x.vq + 4 * x.wr + 16 * x.field
    levels = (['328', 'B20'] if expanded else ['000', '328', 'B20'])
    width = 512 if expanded else 32
    n = len(x)
    imin = 256 if expanded and n == 4 * 2 * 256 * 24 * 9 else 0
    assert n == 4 * len(levels) * (width - imin) * 24 * 9
    for key, universe in [('word', ['A', 'B']), ('sign', [1, -1]), ('lower', levels),
                          ('mask', range(imin, width)), ('cut', range(24)), ('j', range(9))]:
        assert x[key].isin(universe).all(), key
    assert not x.duplicated(['word', 'sign', 'lower', 'mask', 'cut', 'j']).any()
    if expanded and not imin:
        bound('I_off_trigger', x.trigger[x['mask'] < 256], 1e-12)
    if expanded:
        audit['I_off_readout'] = 'analytic, hit requires split/merge' if imin else 'checked row by row'
    bound('clip_' + path.stem, x.trigger - x.trigger.clip(0, 1), 1e-12)
    result = {}
    for key, group in x.groupby(['word','sign','lower']):
        z = group.sort_values(['mask','cut','j']).trigger.to_numpy().reshape(width - imin,24,9)
        result[key] = np.pad(np.clip(z,0.,1.), ((imin,0),(0,0),(0,0)))
    return result


def clocks():
    if os.environ.get('R131_REBUILD_CLOCKS','0') == '1':
        # Recompute the 3 resolutions when auditing the inherited mechanical input.
        for script in ('first_winding.py', 'check_timing.py'):
            subprocess.run([sys.executable, '-B', script], cwd='mechanics', check=True)
        old = engine.read('data/markers.csv')
        new = engine.read('mechanics/timing/markers_0.00625.csv')
        assert len(new) == len(old) == 128
        for r, s in zip(new,old):
            assert all(r[k] == s[k] for k in ('j','letters','loss','changes'))
        for key in ('first_W_P','recordable_P'):
            bound(key, [float(a[key])-float(b[key]) for a,b in zip(new,old) if a['loss']=='1'], 1e-8)
        audit['mechanics'] = '3 grids recomputed and compared to calibration'
    else:
        audit['mechanics'] = 'SHA256-checked calibration from R131'
    rows = engine.read('data/markers.csv')
    markers = {(r['letters'],int(r['j'])):float(r['recordable_P']) if int(r['loss']) else None for r in rows}
    registered = [r for r in rows if int(r['loss'])]
    assert len(registered)==82 and len(markers)==128
    ref = np.mean([float(r['first_W_P']) for r in registered])
    begin = min(float(r['recordable_P']) for r in registered)
    audit.update(clock_events=len(registered), reference_time=float(ref), birth_time=begin)
    return markers,ref,begin


def detector(word, sign, markers, ref, out):
    E = []
    for i in range(24):
        initial = tuple(map(int,(WORDS[word]*2)[i:i+24]))
        flux, states, tape = escape.solve(initial,sign)
        control = escape.check_full(states,tape,sign)
        E.append(flux['E'])
        out.append((word,sign,i,flux['E'],control['vac_E_out'],control['vac_E_in']))
    assert sum(E) == {'A':76,'B':80}[word]
    for r in engine.records:
        if r['word']==word and sign==1:
            i,j = int(r['cut']),int(r['j'])
            assert E[i] == int(r['escaped_bits'])
            assert markers[r['letters'],j] == (float(r['recordable_P']) if int(r['loss']) else None)
    E = np.array(E)
    G = np.roll(E,-sign) - E
    matrices = []
    for use_m in (0,1):
        times = {}
        for i,j in itertools.product(range(24),range(8)):
            t = markers[(WORDS[word]*2)[i:i+4],j] if use_m else ref
            if t is not None:
                times.setdefault(t,np.zeros(24,dtype=int))[i] += 1
        ordered = sorted(times)
        matrices.append((np.array(ordered), np.stack([times[t] for t in ordered])))
    return E,G,matrices


def integrate(arg):
    idx,birth,ts,raw,q = arg
    y = engine.solve('A', w=.02230, F=1., lam=1., q=q, table='L',
                     law=(ts,raw/4608.), birth=birth)
    return idx,q,*y


def unique(flows, birth, t, y):
    # Histories are identified by their actual contents, independently of queue order.
    ts = np.asarray(t,dtype='<f8')
    raw = np.asarray(y,dtype='<f8')
    assert len(ts)==len(raw)>0 and min(raw)>0 and np.all(np.diff(ts)>0)
    key = hashlib.sha256(np.asarray([birth,len(ts)],dtype='<f8').tobytes() +
                         ts.tobytes() + raw.tobytes()).hexdigest()
    flows.setdefault(key,(birth,ts,raw))
    return key


def probability(actual, base):
    # k=2,...,9. The external comparator only sees intervention probabilities.
    p = sum(abs(actual[:,:,j] - base[:,:,j]) for j in range(1,9)) / 8.
    assert np.all((0 <= p) & (p <= 1))
    return p


def sweep(micro, out):
    short = ledger(micro,False)
    ext = micro.with_name('expanded.csv')
    long = ledger(ext,True) if ext.exists() else None
    inert = micro.with_name('inert.csv')
    idle = {}
    if inert.exists():
        r = pd.read_csv(inert,dtype={'lower':str},float_precision='round_trip')
        assert len(r)==1728 and not r.duplicated(['word','sign','lower','cut','j']).any()
        for key, group in r.groupby(['word','sign','lower']):
            idle[key] = group.sort_values(['cut','j']).trigger.to_numpy().reshape(1,24,9)
    audit['input_sha256'] = {}
    for f in (micro, ext, inert):
        if f.exists():
            with f.open('rb') as stream:
                audit['input_sha256'][f.name] = hashlib.file_digest(stream, 'sha256').hexdigest()
    markers,ref,begin = clocks()
    flows, games, cuts, ranks, photons, inactive = {}, {}, [], [], [], {}
    proj = np.array([projection(m) for m in range(64)])
    for w,s in itertools.product('AB',(1,-1)):
        E,dE,matrices = detector(w,s,markers,ref,photons)
        for use_m,(times,T) in enumerate(matrices):
            rank = np.linalg.matrix_rank(T*dE)
            ranks.append((w,s,use_m,len(times),rank,24-rank))
        for lo in ('328','B20'):
            flat = np.arange(64)
            g = (flat & 3) + ((flat >> 3) << 2)
            v = np.where((flat & 4)[:,None,None], short[w,s,lo][g], short[w,s,'000'][g])
            if long is not None:
                x = long[w,s,lo]
                bound('projection_trigger',x[proj]-v,1e-10)
                bound('vacuum_trigger',x[256]-short[w,s,'000'][0],1e-10)
                # All inner channels on except lower collision D.
                if idle:
                    bound('inert_trigger',x[495]-idle[w,s,lo][0],1e-10)
                idle[w,s,lo] = x[495:496]
            fixed = short[w,s,'000'][:1]
            if idle:
                p = probability(idle[w,s,lo],fixed)[0]
                times,T = matrices[1]
                raw = T @ (E+dE*p)
                inactive[w,s,lo] = (unique(flows,begin,times,raw),p.mean(),raw.sum())
            for protocol in ('fixed','matched'):
                base = fixed if protocol=='fixed' else v[flat & 28]
                p = probability(v,base)
                if long is not None:
                    # Keep lower population, radiation, collisions, W,R and I in matched.
                    ix = np.arange(512)
                    expanded_base = fixed if protocol=='fixed' else x[ix & 380]
                    pe = probability(x,expanded_base)
                    bound('projection_probability',pe[proj]-p,1e-10)
                    bound(protocol+'_I_off',pe[:256]-(probability(np.zeros_like(fixed),fixed) if protocol=='fixed' else 0.),1e-10)
                    p = pe
                n = len(p)
                rows = [None] * (4*n)
                for k,u in enumerate(p):
                    bar = E + dE*u
                    for i in range(24):
                        cuts.append((w,s,lo,protocol,k,i,u[i],E[i],dE[i],bar[i]))
                    for mb,(times,T) in enumerate(matrices):
                        raw = T @ bar
                        total = raw.sum()
                        dose = unique(flows,0.,[ref],[total])
                        timing = unique(flows,0.,times,raw)
                        reservoir = unique(flows,begin,times,raw)
                        for hb,key in enumerate((timing,reservoir)):
                            rows[k+n*mb+2*n*hb] = (key,dose,timing,u.mean(),total,raw@times/total)
                games[w,s,lo,protocol] = rows
    save(out/'bbn_cuts.csv','word sign target ref mask cut p E dE Ebar',cuts)
    save(out/'bbn_ranks.csv','word sign M times rank nullity',ranks)
    save(out/'bbn_open.csv','word sign cut E vac_E_out vac_E_in',photons)
    save(out/'bbn_history.csv','id birth time units',
         ((key,b,t,x) for key,(b,ts,raw) in sorted(flows.items()) for t,x in zip(ts,raw)))
    tasks = [(key,*k,q) for key,k in sorted(flows.items()) for q in (1600,3200)]
    audit.update(histories=len(flows),integrations=len(tasks),expanded=long is not None)
    print('R131 unique histories',len(flows),'integrations',len(tasks),flush=True)
    solved = {}
    with ProcessPoolExecutor(int(os.environ['JOBS'])) as pool:
        for j,values in enumerate(pool.map(integrate,tasks),1):
            solved[values[:2]] = np.array(values[2:])
            if j%200==0:
                print('R131',j,len(tasks),flush=True)
    save(out/'bbn_yields.csv','id q D5 Yp Li10 Neff masserr Tmax Tmin directLi10 Be10',
         ((*key,*values) for key,values in solved.items()))
    bound('mass_error',[v[4] for v in solved.values()],1e-7)
    analyse(out,games,solved,inactive,projection,long is not None)


if __name__=='__main__':
    sweep(Path(sys.argv[1]),Path(sys.argv[2]))
