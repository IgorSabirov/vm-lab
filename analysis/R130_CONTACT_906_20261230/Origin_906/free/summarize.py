"""Independently check saved MD histories, paired tests, mesh differences and ring ledgers."""
from pathlib import Path
import csv,hashlib,itertools,json,os
import numpy as np
from scipy.spatial import cKDTree
os.chdir(Path(__file__).resolve().parent)
def read(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))
L=4*4**(1/3)
def wrap(x):return x-L*np.rint(x/L)
def main():
    stats=[];prior=None
    for n in (512,1024,2048):
        data=dict(np.load(f'states{n}.npz'))
        runs=read(f'runs{n}')
        path=read(f'path{n}')
        assert len(data)==8 and len(runs)==16 and len(path)==272
        for r in runs:
            k='s{seed}_d{defect}_b{sign}'.format(**r)
            assert hashlib.sha256(data[k].tobytes()).hexdigest()==r['sha256_xv']
            assert float(r['cross_MD'])==0
        tree=cKDTree(data['s90801_d0_b1'][0,0],boxsize=L)
        WS={k:[tuple(np.bincount(tree.query(x%L)[1],minlength=256))for x in a[:,0]]for k,a in data.items()}
        for r in path:
            occ=WS['s{seed}_d{defect}_b{sign}'.format(**r)][int(r['k'])]
            assert r['nonunit_WS']==' '.join(f'{i}={a}'for i,a in enumerate(occ)if a!=1)
        groups={}
        for r in path:
            key=(r['start'],r['sign'],r['k'])
            assert groups.setdefault(key,r['word'])==r['word']
        h=dict(rate=n,MD_equal_fields=8*16,G_equal_against_first=4*3*16,
             **{f:max(abs(float(r[f]))for r in runs)for f in ['drift','max_echo_x','max_echo_v','cross_MD']})
        for s in [1,-1]:
            same=diff=history=0
            for defect in [0,1]:
                a,b=[WS[f's{seed}_d{defect}_b{s}']for seed in [90801,90802]]
                for i in range(1,16):
                    if a[i]==b[i]:
                        same+=1
                        if a[i+1]!=b[i+1]:
                            diff+=1;history+=a[i-1]!=b[i-1]
            h[f'WS_{s}']=dict(same=same,different_next=diff,different_pre_and_next=history)
        if prior:
            h['mesh_dx']=max(float(np.max(abs(wrap(a[:,0]-prior[k][:,0]))))for k,a in data.items())
            h['mesh_dv']=max(float(np.max(abs(a[:,1]-prior[k][:,1])))for k,a in data.items())
        stats.append(h);prior=data
    qd=read('emission')
    assert len(qd)==96
    sums={}
    for w,s in itertools.product('AB',['1','-1']):
        q=[r for r in qd if r['ring']==w and r['sign']==s]
        assert len({r['cut']for r in q})==len(q)==24
        sums[w+s]={f:sum(int(r[f])for r in q)for f in ('E','steps','created','absorbed','final_rad')}
        for r in q:
            assert int(r['E'])==sum((int(c,16)>>2).bit_count() for c in r['tape']if c!=' ')
    full=read('rings')
    assert len(full)==4360
    for r in read('counts'):
        u=[x for x in full if (r['group'],r['law'])==(x['group'],x['law'])]
        assert len(set(x['word']for x in u))==len(u)==int(r['starts'])
        assert sum(x['plus']!=x['minus']for x in u)==int(r['different'])
        assert sum(len(x['plus'])!=len(x['minus'])for x in u)==int(r['length_step1'])
        assert sum(int(x['first_length'])!=0 for x in u)==int(r['first_length'])
    Path('results.json').write_text(json.dumps(dict(stats=stats,emission=sums),indent=2)+'\n')
if __name__=='__main__':main()
