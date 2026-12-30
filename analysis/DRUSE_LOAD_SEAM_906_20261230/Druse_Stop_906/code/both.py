"""Cross-branch identity of two exposed FCC cores, measured after simulation."""
import json,numpy as np
from episodes import ROOT,write,grains_state
from identity import tracks
def branch(key,s):
    with np.load(ROOT/'paths'/('free_'+key+'_'+s+'.npz'))as z:
        x=z['x'];lab=z['lab'][:,0];idx=z['k']//60
    st=[]
    for j,q in zip(idx,x):
        if j%20:continue
        grains_state(q,0.,lab[j],st)
    assert len(st)==33
    return st,bool((lab==0).sum(axis=1).min()>=.95*lab.shape[1])
def do(key):
    a,ap=branch(key,'p');b,bm=branch(key,'m')
    assert np.array_equal(a[0][0],b[0][0])
    row=dict(body=key,unbroken_plus=int(ap),unbroken_minus=int(bm))
    for name,g in [('t0',a[:1]),('p_late',a[-9:]),('m_late',b[-9:]),
        ('p_base',a[:1]+a[-9:]),('m_base',b[:1]+b[-9:]),
        ('ends',a[-9:]+b[-9:]),('ends_base',a[-9:]+a[:1]+b[-9:]),
        ('p_all',a),('m_all',b),('both_all',b[:0:-1]+a)]:
        tr=tracks(g,len(g));row[name+'_1']=tr['core1'];row[name+'_2']=tr['core2']
        row[name+'_angle']=tr['min_angle']
    for s in 'pm':
        ref=json.loads((ROOT/'analyzed'/('free_'+key+'_'+s+'.json')).read_text())['res']
        assert (row[s+'_late_1'],row[s+'_late_2'])==(ref['core1'],ref['core2'])
    print(key,'unbroken',int(ap and bm),'late ±',row['p_late_2'],row['m_late_2'],'both ends',row['ends_2'],'with t0',row['ends_base_2'],'all',row['both_all_2'],flush=True)
    return row
if __name__=='__main__':
    rows=[do(q.stem)for q in sorted((ROOT/'input').glob('3*.npz'))]
    assert len(rows)==16
    write(ROOT/'tables/both.csv',rows)
