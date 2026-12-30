"""Independent summary and checks from the stored records. NumPy only, no MD import."""
from pathlib import Path
from collections import Counter
import numpy as np
import os,csv,json,hashlib
os.chdir(Path(__file__).resolve().parent)
def read(file):
    with open(file+'.csv')as h:return list(csv.DictReader(h))
def write(file,a):
    with open(file+'.csv','w')as h:
        w=csv.DictWriter(h,fieldnames=a[0],lineterminator='\n')
        w.writeheader();w.writerows(a)
def key(r):
    return tuple(r[k]for k in ('rate','seed','sign','start','k'))
def main():
    assert __debug__
    for r in json.loads(Path('sources.json').read_text())['members']:
        assert hashlib.sha256(Path(r['local']).read_bytes()).hexdigest()==r['sha256']
    gates=read('gates')
    d={key(x):x for x in gates}
    assert len(d)==len(gates)==2368
    sim=[r for r in gates if r['rate']=='2048']
    assert len(sim)==2048
    old=read('source/history/transfer')
    for r in old:
        if r['rate']!='2048':continue
        for i,t in [('1','w'),('2','u')]:
            for k in range(16):
                b=d['2048',r['seed'],r['sign'],r[t],str(1+k)]
                assert (b['W'],b['R'],b['ring'])==(r['W'+i][k],r['R'+i][k],r['words'+i].split('|')[k])
    for b in gates:
        a=d['2048',*key(b)[1:]]
        assert all(a[i]==b[i]for i in ('ring','length','R','W','B'))
        if int(b['active']):
            assert abs(float(b['in_path'])+float(b['test']))<1e-10
            assert int(b['R'])==int(float(b['test'])<0)
    allerr=[]
    for r in read('independent/trajectory'):
        b=d[r['rate'],'90816','-1',r['word'],r['k']]
        assert b['ring']==r['after'] and b['W']==r['W'] and b['R']==r['R']
        allerr.append([abs(float(b['r'])-float(r['r'])),abs(float(b['lab_before'])-float(r['d']))])
    assert len(allerr)==96 and np.max(allerr)<1e-8
    checks=[]
    for r in read('source/history/selected'):
        for i,t in [('1','w'),('2','u')]:
            idx=(r['rate'],r['seed'],r['sign'],r[t],r['k'])
            if idx in d and r['test'+i]:
                checks.append(abs(float(r['test'+i])-float(d[idx]['test'])))
    assert max(checks)<1e-8
    out=[]
    for n in ['1024','2048','4096']:
        for r in old:
            if r['rate']!='2048' or not int(r['first_R']):continue
            for t in ['w','u']:
                a=d[n,r['seed'],r['sign'],r[t],r['first_R']]
                out.append(a)
    assert len(out)==24 and not any(int(a['pair_in'])+int(a['pair_out']) for a in out)
    write('returns',out)
    micro=[]
    for f in sorted(Path('detail').glob('*.npz')):
        seed,s,w,n=f.stem.split('_');m=int(n)//8
        z=np.load(f);r=z['micro'][:,:,0]
        assert r.shape==(16,m+1)
        assert np.max(abs(r[1:,0]-r[:-1,-1]))<1e-10
        assert z['at_gate'].shape==(16,4,256,3)
        u=np.r_[r[0,0],r[:,1:].ravel()]
        micro.append(dict(seed=seed,sign=s,start=w,rate=n,points=len(u),rmin=min(u),rmax=max(u),crossings=sum((u[1:]<2.3)!=(u[:-1]<2.3))))
    assert len(micro)==33
    write('micro_summary',micro)
    bins=[]
    for name,g in [('all',sim),('interior',[r for r in sim if 1<int(r['k'])<16])]:
        for f,a in [('all',g),('on',[r for r in g if r['active']=='1']),('off',[r for r in g if r['active']=='0'])]:
            q=dict(window=name,active=f,n=len(a),R=sum(int(r['R'])for r in a),rmax=max(float(r['r'])for r in a))
            for t in ['pair','end','any']:q[t]=sum(int(r[t+'_in'])+int(r[t+'_out'])>0 for r in a)
            bins.append(q)
    write('counts',bins)
    hot2=read('ordered')
    assert len(hot2)==48
    for r in hot2:
        a=d[r['rate'],'90816','-1','593A0',r['k']]
        assert a['W']==r['W'] and (r['W']=='0' or a['B']==r['B'])
        assert int(r['k'])>12 or a['ring']==r['ring']
        if r['k']=='13':assert a['length']!=r['length']
    c=read('cold_steps');u=read('cold_cases')
    assert all(2*float(q['max_shift'])<float(q['gap'])for q in c)
    base=[r for r in u if r['rate']=='2048'];assert len(base)==64
    for r in u:
        b=next(z for z in base if all(r[i]==z[i]for i in ('seed','sign','w','u')))
        assert all(r[i]==b[i]for i in ('meet','first_R','first_length','lengths'))
        paths=[[q for q in c if q['start']==r[k]and all(q[j]==r[j]for j in ('rate','seed','sign'))]for k in ['w','u']]
        assert all(len(x)==16 for x in paths)
        t=next((k+1 for k,(a,b)in enumerate(zip(*paths))if k<15 and a['named']==b['named']),0)
        assert t==int(r['meet'])
        if t:
            for f,g in [('first_R','named'),('first_R','R'),('first_length','length')]:
                assert int(r[f])==next((k+1 for k,(a,b)in enumerate(zip(*paths))if k>=t and a[g]!=b[g]),0)
    assert len(u)==70
    scores=[]
    for label,p,q in [('cold',[x for x in read('linear_steps')if x['mode']=='memory'],[x for x in c if x['rate']=='2048'and x['start']!='2D2540']),('new',read('forecast'),read('validation'))]:
        assert len(p)==len(q)==2048
        ref={key(x)[1:]:x for x in q}
        diff=[x for x in p if any(x[f]!=ref[key(x)[1:]][f] for f in ['W','R','named','ring'])]
        raw=[x for x in q if int(x['W'])]
        assert all(2*float(x['max_shift'])<float(x['gap'])for x in q)
        scores.append(dict(label=label,N=len(q),differ=len(diff),paths_differ=len(set(key(r)[1:4] for r in diff)),
              enabled=len(raw),swap=sum(int(x['R'])for x in q),max_shift=max(float(x['max_shift'])for x in q)))
    write('scores',scores)
    print('All hot checks, max error r,d:',np.max(allerr,axis=0),'archive max error',max(checks))
    print('Cold cases and common bound',len(base),max(float(x['max_shift'])for x in c),min(float(x['gap'])for x in c))
    print('Scores',scores)
if __name__=='__main__':main()
