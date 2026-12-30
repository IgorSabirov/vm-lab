"""Reproduce the offline M1 phase-symbol comparison, Python 3.10+ standard library.
Optional --sources takes the two PR directories or their parent (requires NumPy).
"""
import argparse, csv, gzip, hashlib, importlib.util, itertools, json, os
from collections import Counter
from bisect import bisect_right
from pathlib import Path
from math import floor
from io import StringIO
ROOT=Path(__file__).resolve().parent
steps=['250','125','62.5','31.25','15.625']
names=['t','A1','B1']
orders=list(itertools.permutations(range(3)))
def local(a,b):
    # Gray quarter-turns, interleaved as c1 b1 c0 b0.
    m,n=([0,1,3,2][floor(4*(u%1)+.5)%4] for u in (a,b))
    return m%2+2*(n%2)+4*(m//2)+8*(n//2)
def guard(u):return abs(360*u%90-45)<=5
def phase_rows(v,order,oracle=None):
    ref,x,y=[v[j]for j in order]
    for k,t in enumerate(ref):
        code='-';flags=[];fractions=[]
        if k==0 or k==len(ref)-1:flags.append('end')
        for label,series in zip(('b','c'),(x,y)):
            i=bisect_right(series,t)
            if i==0 or i==len(series):flags.append('missing_'+label);continue
            u=(t-series[i-1])/(series[i]-series[i-1]);fractions.append(u)
            if oracle:assert guard(u)==oracle.near_boundary(u)
            if guard(u):flags.append('guard_'+label)
        if 'end' not in flags and len(fractions)==2:
            if oracle:assert local(*fractions)==oracle.symbol(*fractions)
            code='?' if flags else format(local(*fractions),'X')
        yield code,tuple(flags)
def parse_sources(folders):
    import numpy as np
    def locate(name):
        options=[p for folder in folders for p in Path(folder).rglob(name)]
        fresh=[p for p in options if hashlib.sha256(p.read_bytes()).hexdigest()==sha[name]]
        if not fresh:raise ValueError('Missing source or wrong hash: '+name)
        return fresh[0]
    sha=json.loads((ROOT/'sources.json').read_text())['sha256']
    spec=importlib.util.spec_from_file_location('encode',locate('encode.py'))
    oracle=importlib.util.module_from_spec(spec);spec.loader.exec_module(oracle)
    arrays={}
    for dt in steps:
        x=np.load(locate('run_'+dt+'.npz'),allow_pickle=False)['times']
        v={}
        for i,pair in enumerate(x):
            for branch,series in zip('OS',pair):
                row=[z[np.isfinite(z)].tolist() for z in series]
                assert row[1]==row[2]==row[3] and row[4]==row[5]==row[6]
                v[branch+str(i)]=[row[j]for j in (0,1,4)]
        arrays[dt]=v
    n=0
    with locate('all_ticks.csv').open()as f:
        for r in csv.DictReader(f):
            i=['t','A','B'].index(r['channel'][0])
            assert arrays[steps[-1]][r['branch']+r['row']][i][int(r['event'])-1]==float(r['seconds'])
            n+=1
    assert n==28765
    return arrays,oracle
def pack(arrays):
    # Accumulate exact integer differences in binary units 2^-80 seconds.
    out=StringIO();w=csv.writer(out)
    for dt,V in arrays.items():
        for key,v in V.items():
            for j,seq in enumerate(v):
                q=[0]+[int(t*2**80) for t in seq]
                assert [z/2**80 for z in q[1:]]==seq
                w.writerow([dt,key,j]+[b-a for a,b in zip(q,q[1:])])
    (ROOT/'intervals.csv.gz').write_bytes(gzip.compress(out.getvalue().encode(),mtime=0))
def read():
    out={dt:{} for dt in steps}
    with gzip.open(ROOT/'intervals.csv.gz','rt')as f:
        for dt,key,j,*diffs in csv.reader(f):
            out[dt].setdefault(key,[None]*3)[int(j)]=[z/2**80 for z in itertools.accumulate(map(int,diffs))]
    return out
def analyze(arrays,oracle):
    lines=StringIO();w=csv.writer(lines)
    w.writerow(['step_us','run','reference','first','second','symbols'])
    output=[]
    for dt in steps:
        V=arrays[dt];assert len(V)==64 and all(len(v[0])==64 for v in V.values())
        lengths=[b-a for v in V.values()for seq in v for a,b in zip(seq,seq[1:])]
        # Check feasibility, no durations are rejected on this family.
        assert max(lengths)/1.25 < 0.56 < min(lengths)/.75
        raw={k:[list(phase_rows(v,o,oracle)) for o in orders]for k,v in V.items()}
        W={k:tuple(''.join(x[0]for x in r)for r in seqs) for k,seqs in raw.items()}
        for k,r in W.items():
            for o,code in zip(orders,r):
                w.writerow([dt,k,*[names[q]for q in o],code])
        counts=Counter(''.join(t[0]for t in W.values()))
        def collisions(F):
            return [(i,j)for i in range(32)for j in range(32)if F['O'+str(i)]==F['S'+str(j)]]
        overlap=collisions(W)
        assert overlap==[(2,28)]
        first=[]
        for i in range(32):
            a,b=W['O'+str(i)][0],W['S'+str(i)][0]
            first.append(next(n+4 for n,(x,y) in enumerate(zip(a,b))if x!=y and x not in '-?' and y not in '-?'))
        periods=[V[k][0][1]-V[k][0][0]for k in ('O2','S28')]
        output.append(dict(step_us=dt,central_counts=dict(sorted(counts.items())),central_pairs=collisions({k:s[0]for k,s in W.items()}),
                           all_orders_pairs=overlap,all_orders_with_skip_reasons=collisions(raw),
                           changed_within_all_32_pairs=len(first),earliest_tick=min(first),latest_tick=max(first),
                           seconds_4_to_5=periods,S28_minus_O2_ms=1000*(periods[1]-periods[0]),
                           admissible_period_s=[max(lengths)/1.25,min(lengths)/.75]))
    return lines.getvalue().encode(),(json.dumps(output,indent=2)+'\n').encode()
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--sources',nargs='+',help='folders with the seven GitHub inputs')
    p.add_argument('--build',action='store_true',help='regenerate files from verified inputs')
    a=p.parse_args()
    oracle=None
    if a.sources:
        inputs,oracle=parse_sources(a.sources)
        if a.build:pack(inputs)
        assert inputs==read()
    elif a.build:p.error('--build requires --sources')
    for n,r in zip(('symbols.csv','result.json'),analyze(read(),oracle)):
        if a.build:(ROOT/n).write_bytes(r)
        assert (ROOT/n).read_bytes()==r
    print('Five grids passed. O2 and S28 have identical six symbol streams.')
    print('Difference in central interval 4 to 5, ms:',json.loads(r)[-1]['S28_minus_O2_ms'])
