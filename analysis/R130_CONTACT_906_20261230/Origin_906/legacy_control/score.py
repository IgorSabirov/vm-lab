"""Summarise the matched contrasts in each case before pooling cases."""
from collections import defaultdict
import csv
from fractions import Fraction as F
from math import isclose,pi,cos
from statistics import mean
from compute import HERE,SEEDS,SIGNS,RATES,save

def read(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f))

def event(r,kind):
    return int(bool(r['first_'+kind]))

def case(rows):
    keep,erase,*rot=rows
    assert keep['mode']=='keep' and erase['mode']=='erase'
    assert [int(t['azimuth_id']) for t in rot]==list(range(1,13))
    assert all(t['mode']=='cone' for t in rot)
    for a,b in zip(rot[::2],rot[1::2],strict=True):
        assert isclose(abs(float(a['theta'])-float(b['theta'])),pi,abs_tol=1e-12,rel_tol=0)
    for r in rows:
        assert len(r['active'])==len(r['swap'])==len(r['words'].split('|'))==16
        assert list(map(len,r['words'].split('|')))==list(map(int,r['lengths'].split('|')))
        for name,key in (('word','words'),('length','lengths')):
            pairs=zip(keep[key].split('|'),r[key].split('|'),strict=True)
            k=next((i for i,(x,y) in enumerate(pairs,1) if x!=y),0)
            assert k==int(r['first_'+name] or 0)
    # Geometric diagnostic only. For equal masses, relative velocities before
    # and after W differ along the pair normal, so the radial component of a
    # rotation divided by that of erase is (1+c)*cos(theta)-c.
    c=1-.5*(float(keep['chord'])/float(keep['relative_speed']))**2
    assert -1.-1e-12<=c<=1.+1e-12
    ratios=[(1+c)*cos(float(t['theta']))-c for t in rot]
    row={k:int(keep[k]) for k in ('rate','seed','sign','fork')}
    row.update(cone_radius=keep['cone_radius'],chord=keep['chord'],
               cos_angle=c,whole_cone_erase_sign=int(c<-.5),
               sampled_erase_sign=sum(x>0 for x in ratios),
               degenerate=int(float(keep['cone_radius'])<1.e-12),
               min_abs_test=min(float(t['min_abs_test']) for t in rows))
    for kind in ('length','word'):
        n=sum(event(t,kind) for t in rot)
        y=event(erase,kind)
        key=kind+'s'
        row.update({f'erase_{kind}':y, f'rot_{kind}':n,
                    f'fraction_{kind}':float(F(n,12)),
                    f'paired_{kind}':str(y-F(n,12)),
                    f'distinct_{kind}_paths':len({t[key] for t in rot}),
                    f'same_as_erase_{kind}':sum(t[key]==erase[key] for t in rot),
                    f'opposite_disagree_{kind}':sum(event(a,kind)!=event(b,kind)
                          for a,b in zip(rot[::2],rot[1::2],strict=True))})
    return row

def aggregate(rows,rate,group,label):
    row=dict(rate=rate,group=group,label=label,cases=len(rows),rotations=12*len(rows))
    for kind in ('length','word'):
        e=sum(r[f'erase_{kind}'] for r in rows)
        n=sum(r[f'rot_{kind}'] for r in rows)
        dn=[F(r[f'paired_{kind}']) for r in rows]
        diff=mean(dn)
        assert diff==F(e,len(rows))-F(n,12*len(rows))
        variety=[r[f'distinct_{kind}_paths'] for r in rows]
        row.update({f'erase_{kind}':e,f'rot_{kind}':n,
                    f'erase_rate_{kind}':e/len(rows),f'rot_rate_{kind}':n/(12*len(rows)),
                    f'paired_{kind}':str(diff), f'pp_{kind}':100*float(diff),
                    f'positive_{kind}':sum(v>0 for v in dn),
                    f'zero_{kind}':sum(v==0 for v in dn),
                    f'negative_{kind}':sum(v<0 for v in dn),
                    f'min_paths_{kind}':min(variety),f'max_paths_{kind}':max(variety),
                    f'avg_paths_{kind}':mean(variety),
                    f'mixed_event_{kind}':sum(0<r[f'rot_{kind}']<12 for r in rows),
                    f'same_as_erase_{kind}':sum(r[f'same_as_erase_{kind}'] for r in rows),
                    f'opposite_disagree_{kind}':sum(r[f'opposite_disagree_{kind}'] for r in rows)})
    return row

def main():
    groups=defaultdict(list)
    for t in read('paths.csv'):
        groups[tuple(int(t[k]) for k in ('rate','seed','sign'))].append(t)
    assert len(groups)==len(RATES)*len(SEEDS)*len(SIGNS)
    matches=read('archive.csv')
    assert len(matches)==64 and sum(int(m['matched_ticks']) for m in matches)==2048
    cases=[case(groups[rate,seed,s]) for rate in RATES for seed in SEEDS for s in SIGNS]
    save('cases.csv',cases)
    result=[]
    for rate in RATES:
        sub=[r for r in cases if r['rate']==rate]
        result.append(aggregate(sub,rate,'all','all'))
        for s in SIGNS:
            result.append(aggregate([r for r in sub if r['sign']==s],rate,'sign',s))
        for seed in SEEDS:
            result.append(aggregate([r for r in sub if r['seed']==seed],rate,'seed',seed))
    save('summary.csv',result)
    # Descriptive: count complete ordered paths, ignoring the seed and azimuth.
    diversity=[]
    for rate in RATES:
        for s in SIGNS:
            for key in ('words','lengths'):
                reference=[]
                random=[]
                for seed in SEEDS:
                    keep,erase,*rot=groups[rate,seed,s]
                    reference.append((keep[key],erase[key]))
                    random.extend((keep[key],r[key]) for r in rot)
                hits=[p for p in random if p[0]!=p[1]]
                old_hits=[p for p in reference if p[0]!=p[1]]
                diversity.append(dict(rate=rate,sign=s,observable=key,erase=len(reference),
                    erase_pairs=len(set(reference)),erase_changed=len(old_hits),
                    erase_changed_pairs=len(set(old_hits)),rot=len(random),rot_pairs=len(set(random)),
                    rot_changed=len(hits),rot_changed_pairs=len(set(hits)),
                    rot_changed_matching_any_erase_pair=sum(p in set(old_hits) for p in hits)))
    save('diversity.csv',diversity)
    changes=[]
    for seed in SEEDS:
        for s in SIGNS:
            pairs=list(zip(groups[1024,seed,s],groups[2048,seed,s],strict=True))
            assert all(a['theta']==b['theta'] for a,b in pairs)
            fields=('fork','active','swap','words','lengths','first_word','first_length')
            changes.append(dict(seed=seed,sign=s,paths=len(pairs),
                     **{f'diff_{k}':sum(a[k]!=b[k] for a,b in pairs) for k in fields}))
    save('mesh.csv',changes)
    print('Changes on refinement', {k:sum(r[k] for r in changes) for k in changes[0] if k.startswith('diff')})
    for row in result:
        if row['group']!='seed':print(row)
    allpaths=[r for rows in groups.values() for r in rows]
    print('Max errors',{k:max(float(r[k]) for r in allpaths) for k in ['dp','dK','d_speed','d_chord','d_norm']})
    print('Smallest cone radius and abs(active test)',min(float(r['cone_radius']) for r in allpaths),
          min(float(r['min_abs_test']) for r in allpaths))
if __name__=='__main__':main()
