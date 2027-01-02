"""Finite cube analysis for R131. The contents of the old Parts tables are never solver inputs."""
from contextlib import ExitStack
from functools import lru_cache
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
HEAD = 'word sign target ref q'
KEYS = HEAD.split()
YIELDS = 'D5 Yp Li10 Neff masserr Tmax Tmin directLi10 Be10'
METRICS = ('pbar units mean_t D Y Li Neff dose_D dose_Y dose_Li time_D time_Y time_Li '
           'store_D store_Y store_Li').split()
audit = {'max_abs': {}}


def save(path, columns, rows):
    with path.open('w', newline='') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow(columns.split())
        writer.writerows(rows)


def bound(name, delta, tolerance=1e-6):
    magnitude = float(np.max(np.abs(delta)))
    if not np.isfinite(magnitude) or magnitude > tolerance:
        raise ArithmeticError((name,magnitude,tolerance))
    audit['max_abs'][name] = max(magnitude, audit['max_abs'].get(name,0.))


@lru_cache(None)
def basis(n):
    k = np.arange(1<<n)
    pop = np.array([m.bit_count() for m in range(1<<n)])
    share = np.zeros((n,len(k)))
    order = np.zeros_like(share)
    for i in range(n):
        pos = (k & (1<<i)) != 0
        share[i,pos] = 1./pop[pos]
        order[i,~pos] = [1./(n*math.comb(n-1,j)) for j in pop[~pos]]
    return k, pop, share, order


def transform(x,sign):
    y = x.copy(order='C')
    for i in range(len(x).bit_length()-1):
        block = y.reshape(-1,2,1<<i,x.shape[1])
        block[:,1] += sign * block[:,0]
    return y


def coefficients(x):
    n = len(x).bit_length()-1
    k,pop,share,order = basis(n)
    terms = transform(x,-1)
    phi = share @ terms
    bound('inverse',transform(terms,1)-x)
    bound('closure',phi.sum(0)-(x[-1]-x[0]))
    bound('path_by_factor',phi[:,3:6]-phi[:,7:].reshape(n,3,3).sum(1))
    stats = []
    for i in range(n):
        off = k[order[i]>0]
        effects = x[off+(1<<i)] - x[off]
        bound('two_methods',order[i,off]@effects-phi[i])
        stats.append([phi[i],effects[0],effects[-1],effects.min(0),effects.max(0)])
    return terms,phi,np.asarray(stats)


def columns(rows,ys,q):
    ix = np.array([[ys[key,q] for key in r[:3]] for r in rows])
    return np.array([r[3:] for r in rows]), ix


def metrics(probes,z):
    actual,dose,schedule = (z[:,i,:3] for i in range(3))
    def ratio(a,b):
        return 1e6*np.log(a/b)
    # Anchor path effects at the starting coalition, even when I=0 gives p>0.
    # At mask=0 both external switches are off, so all three anchor histories coincide.
    assert np.array_equal(actual[0],dose[0]) and np.array_equal(actual[0],schedule[0])
    x = np.column_stack((probes, ratio(actual,actual[0]), z[:,0,3],
                         ratio(dose,dose[0]), ratio(schedule,dose), ratio(actual,schedule)))
    bound('path_all',x[:,3:6]-x[:,7:].reshape(len(x),3,3).sum(1))
    return x


def reference():
    d = HERE / 'reference'
    spec = json.loads((HERE/'sources.json').read_text())['parts']
    for name in ('yields.csv','lower_bbn.csv'):
        if hashlib.sha256((d/name).read_bytes()).hexdigest() != spec['results/'+name]:
            raise ValueError(f'Corrupt benchmark {name}')
    # Recreate the historical row order only to verify lossless dictionary packing.
    with (d/'vectors.csv').open() as stream:
        header,*table = csv.reader(stream)
    sha = hashlib.sha256(('word,sign,target,ref,mask,'+','.join(header)+'\n').encode())
    with (d/'index.csv').open() as stream:
        next(stream)
        for w,s,lo,prot,*indices in csv.reader(stream):
            for m,shift in itertools.product(range(64),(0,128,64,192)):
                row = [w,s,lo,prot,str(m+shift),*table[int(indices[m+shift])]]
                sha.update((','.join(row)+'\n').encode())
    if sha.hexdigest() != spec['results/cases.csv']:
        raise ValueError('Corrupt benchmark index or vectors')
    vv = pd.read_csv(d/'vectors.csv',float_precision='round_trip').to_numpy()
    prior = pd.read_csv(d/'yields.csv',float_precision='round_trip')
    ref = {}
    for q in (1600,3200):
        ys = prior[prior.q==q].sort_values('id')
        assert np.array_equal(ys.id,np.arange(len(ys)))
        y = ys[YIELDS.split()].to_numpy()
        with (d/'index.csv').open() as f:
            next(f)
            for w,s,lo,prot,*indices in csv.reader(f):
                v = vv[np.array(indices,dtype=int)]
                ref[w,int(s),lo,prot,q] = (v[:,3:], y[v[:,:3].astype(int)])
    assert len(ref)==32
    return ref


def compare(case, probes, z, ref, audit_rows):
    p,y = ref[case]
    prior = metrics(p,y)
    fresh = metrics(probes,z)
    blocks = [('coalition',METRICS,fresh-prior)]
    for i,stage in enumerate(('actual','dose','schedule')):
        blocks.append((stage,YIELDS.split(),z[:,i]-y[:,i]))
    for stage,names,delta in blocks:
        for i,k in enumerate(names):
            r = float(np.max(np.abs(delta[:,i])))
            tol = 1e-6 if stage=='coalition' and k not in METRICS[:3]+['Neff'] else 1e-8
            bound('Parts_'+stage+'_'+k,r,tol)
            audit_rows.append((*case,stage,k,len(delta),r,tol))


class Tables:
    def __init__(self,out,prefix,bits,stack):
        self.bits = bits
        self.prefix = prefix
        self.names = [''.join(c for i,c in enumerate(bits) if m&(1<<i)) or 'base' for m in range(1<<len(bits))]
        self.prev = {}
        self.writers = {}
        fields = ' '.join(METRICS)
        for tag,hdr in {
            'absolute':'mask name pbar units mean_t ' + YIELDS + ' id dose_id time_id',
            'coalitions':'mask name ' + fields,
            'terms':'mask name order ' + fields,
            'shapley':'metric player phi alone last low high',
            'summary':'metric base full change singles joint largest_term coefficient',
            'grouped':'metric player grouped sum_individual',
            'grid':'metric max_phi max_mask full_change',
            'external':'inner_mask metric none M_only H_only both delta_M delta_H interaction_MH'
        }.items():
            f = stack.enter_context((out/(prefix+'_'+tag+'.csv')).open('w',newline=''))
            writer = csv.writer(f,lineterminator='\n')
            writer.writerow(((HEAD if tag!='grid' else 'word sign target ref')+' '+hdr).split())
            self.writers[tag] = writer

    def absolute(self,case,rows,probes,z):
        self.writers['absolute'].writerows((*case,m,self.names[m],*p,*y,*r[:3])
            for m,(r,p,y) in enumerate(zip(rows,probes,z[:,0])))

    def put(self,case,x):
        names = self.names
        n = len(self.bits)
        assert len(x)==len(names)
        k,pop,share,order = basis(n)
        t,phi,stats = coefficients(x)
        write = self.writers
        write['coalitions'].writerows((*case,m,names[m],*a) for m,a in enumerate(x))
        write['terms'].writerows((*case,m,names[m],m.bit_count(),*a) for m,a in enumerate(t))
        write['shapley'].writerows((*case,c,p,*stats[i,:,j]) for j,c in enumerate(METRICS)
                                   for i,p in enumerate(self.bits))
        single = [stats[:,1,j].sum() for j in range(len(METRICS))]
        mixed = k[pop>=2]
        largest = mixed[np.abs(t[mixed]).argmax(axis=0)]
        for j,c in enumerate(METRICS):
            b,f,idx = x[0,j],x[-1,j],largest[j]
            write['summary'].writerow((*case,c,b,f,f-b,single[j],f-b-single[j],names[idx],t[idx,j]))
        # W,R are separately tested and also treated as a joint physical switch.
        groups = [((3 if b=='W' else 1)<<i) for i,b in enumerate(self.bits) if b!='R']
        idx = [sum(v for i,v in enumerate(groups) if m&(1<<i)) for m in range(1<<len(groups))]
        folded = coefficients(x[idx])[1]
        write['grouped'].writerows((*case,c,names[g],folded[i,j],
            sum(phi[t,j] for t in range(n) if g&(1<<t)))
            for j,c in enumerate(METRICS) for i,g in enumerate(groups))
        # M,H conditional 2x2 at every possible setting of the internal switches.
        inner = len(x)//4
        a,b,c,d = np.split(x,4)
        bound('H_leaves_release',np.r_[c[:,:3]-a[:,:3],d[:,:3]-b[:,:3]],1e-10)
        bound('M_leaves_p',b[:,0]-a[:,0],1e-10)
        if 'I' in self.bits:
            for v in (a,b,c,d):
                bound('I_off_independent',v[:inner//2]-v[0])
        full = np.stack((a,b,c,d,b-a,c-a,d-b-c+a),axis=2)
        for j,metric in enumerate(METRICS[:7]):
            write['external'].writerows((*case,m,metric,*row)
                for m,row in enumerate(full[:,j,:]))
        if case[-1]==1600:
            self.prev[case[:-1]] = phi,x
        else:
            old_phi,old_x = self.prev.pop(case[:-1])
            write['grid'].writerows((*case[:-1],name,np.max(np.abs(phi[:,j]-old_phi[:,j])),
                np.max(np.abs(x[:,j]-old_x[:,j])),abs((x[-1,j]-x[0,j])-(old_x[-1,j]-old_x[0,j])))
                for j,name in enumerate(METRICS))


def check_grouping(long, short):
    # Collapse m,r,D to one coordinate, fix I=1. The empty coefficient changes
    # because the two games use different origins for the log contrasts.
    before = transform(long,-1)
    after = transform(short,-1)
    summed = np.zeros_like(after)
    for m,row in enumerate(before):
        target = (m & 3) | (4 if m & 28 else 0) | ((m & 224)>>2) | ((m & 1536)>>3)
        summed[target] += row
    bound('projection_nonempty_terms',summed[1:]-after[1:])
    bound('projection_absolute_origin',summed[0,[0,1,2,6]]-after[0,[0,1,2,6]])


def analyse(out,games,solved,inactive,projection,expanded):
    checks,control = [],[]
    ref = reference()
    with ExitStack() as stack:
        eight = Tables(out,'bbn','VQDWRFMH',stack)
        eleven = Tables(out,'bbn11','VQmrDWRFIMH',stack) if expanded else None
        signed = {}
        def expanded_block(case, values):
            w,s,lo,prot,q = case
            eleven.put(case,values)
            key = w,lo,prot,q
            if s==1:
                signed[key] = values
            else:
                eleven.put((w,'diff',lo,prot,q),signed.pop(key)-values)

        for w,s,prot in itertools.product('AB',(1,-1),('fixed','matched')):
            pair = {}
            for lo in ('328','B20','shift'):
                if lo!='shift':
                    raw = games[w,s,lo,prot]
                    rows = [raw[projection(m)] for m in range(256)] if expanded else raw
                else:
                    rows = [games[w,s,('B20' if m&4 else '328'),prot][projection(m|4) if expanded else m|4]
                            for m in range(256)]
                for q in (1600,3200):
                    case = (w,s,lo,prot,q)
                    p,z = columns(rows,solved,q)
                    values = metrics(p,z)
                    eight.put(case,values)
                    if lo=='shift':
                        continue
                    compare(case,p,z,ref,checks)
                    eight.absolute(case,rows,p,z)
                    if expanded:
                        a,b = columns(raw,solved,q)
                        long = metrics(a,b)
                        eleven.absolute(case,raw,a,b)
                        expanded_block(case,long)
                        check_grouping(long,values)
                        projected = long[[projection(m) for m in range(256)]].copy()
                        # A distinct anchor in the expanded cube changes only log contrasts.
                        projected[:,3:6] -= projected[0,3:6]
                        projected[:,7:] -= projected[0,7:]
                        bound('projection_response',projected-values)
                    else:
                        long = None
                    if lo=='328':
                        pair[q] = values,long
                    else:
                        k = (w,s,'pair',prot,q)
                        eight.put(k,values-pair[q][0])
                        if expanded:
                            expanded_block(k,long-pair[q][1])
                    if prot=='fixed' and inactive:
                        key,pbar,total = inactive[w,s,lo]
                        middle = np.r_[pbar,total,1e6*np.log(solved[key,q][:3]/z[0,0,:3])]
                        for k,j in enumerate((0,1,3,4,5)):
                            v0,v1,mid = values[251,j],values[-1,j],middle[k]
                            control.append((w,s,lo,q,METRICS[j],v0,mid,v1,mid-v0,v1-mid,v1-v0))
        assert not signed and not eight.prev and (not expanded or not eleven.prev)
    save(out/'bbn_reference.csv',HEAD+' stage metric comparisons max_abs tolerance',checks)
    if control:
        dest = out/'bbn_lower.csv'
        save(dest,'word sign target q metric vacuum inert active occupancy collision total',control)
        old = pd.read_csv(HERE/'reference/lower_bbn.csv',float_precision='round_trip')
        new = pd.read_csv(dest,float_precision='round_trip')
        assert old.iloc[:,:5].equals(new.iloc[:,:5])
        bound('Parts_lower_bbn',new.iloc[:,5:].to_numpy()-old.iloc[:,5:].to_numpy())
    audit['Parts_checks'] = sum(a[-3] for a in checks)
    audit['Parts_byte_match'] = {}
    spec = json.loads((HERE/'sources.json').read_text())
    for name in ('bbn_coalitions','bbn_terms','bbn_shapley','bbn_summary','bbn_grouped'):
        filename = name+'.csv'
        audit['Parts_byte_match'][filename] = (hashlib.sha256((out/filename).read_bytes()).hexdigest()
                                                    == spec['parts']['results/'+filename])
    audit['games'] = {'VQDWRFMH':64}
    if expanded:
        audit['games']['VQmrDWRFIMH'] = 72
    (out/'bbn_checks.json').write_text(json.dumps(audit,indent=2,sort_keys=True)+'\n')
    print('R131 complete',audit['games'],'max closure',audit['max_abs']['closure'],flush=True)
