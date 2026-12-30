import csv,sys,math
from pathlib import Path
dest=Path(sys.argv[1])
def rows(n,where=dest):
    return list(csv.DictReader(open(where/(n+'.csv'))))
for f in sorted(Path('out').glob('*.csv')):
    n=f.stem
    if n not in ('mechanical','q7','joint','avg','contrasts'):
        assert f.read_bytes()==(dest/f.name).read_bytes(),n
        continue
    a,b=rows(n),rows(n,Path('out'))
    mx=0
    for x,y in zip(a,b,strict=True):
        assert list(x)==list(y)
        for k in x:
            if x[k]==y[k]:continue
            err=abs(float(x[k])-float(y[k]));mx=max(err,mx)
            tol=1e-7 if k in ['T38','time_s','abs_error_s']else (1e-4 if k=='dt_ms'else 1e-9)
            assert err<=tol,(n,k,err)
    print(n,len(a),mx)
p={(r['sign'],r['k'],r['readout']):r for r in rows('partitions')}
for k in ['3','8']:
    assert len({p['both',k,j]['members'] for j in ['O','P','D']})==1
    assert len({p['both',k,j]['members']for j in ['PME','DME','OME','LME']})==1
assert int(p['both','3','PME']['unique'])==28 and float(p['both','3','PME']['H_pi'])==0
assert all(float(p['both','3',j]['H_pi'])>0 for j in ('PM','PE','ME'))
counts={x:len([y for y in rows('required')if y['missing']==x])for x in 'MPE'}
assert counts==dict(M=6,P=6,E=6)
if (dest/'joint.csv').exists():
    a=rows('joint')
    assert len(a)==164
    def get(r):return [r[x]for x in ('word','sign','ticks')]
    err=max(abs(float(r[key])-float(q[key]))for r in a if r['L']=='32'for q in a if q['L']=='64' and get(r)==get(q)for key in ['TV_mask','TV_named','TV_length','delta0B7'])
    print('joint: cross-cutoff',err);assert err<1e-10
    assert max(float(r['max_err_norm'])for r in a)<1e-10
print('OK')
