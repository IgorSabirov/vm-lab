"""Check the claims embedded in this specific publication before building its viewer."""
from pathlib import Path
import csv,numpy as np,json
from grains import analyze
p=Path(__file__).resolve().parents[1]
def rows(name):
    with (p/'tables'/(name+'.csv')).open()as f:return list(csv.DictReader(f))
c=rows('cases'); r=rows('alternative'); e=rows('pure')
assert [len(k) for k in (c,r,e)]==[118,31,5]
assert [tuple(int(s[a])for a in ('total','intact','split','mechanical','druse_both'))for s in rows('groups')]==[
 (24,3,21,3,0),(24,4,20,2,0),(24,0,24,0,0),(8,0,8,0,0),(16,12,4,8,7),(7,0,7,0,0)]
assert [(j['code'],int(j['orient']))for j in r[:24]if int(j['orient'])>=2]==[('06_p_075',2)]
assert all(j['mechanical']=='1' for j in r[:24])
assert [sum(int(j[k])for j in r[24:])for k in ('intact','mechanical','druse_both')]==[7,4,3]
a={z['code']:z for z in c+e}
assert len({z['code'] for z in c+e+r if z not in r[24:]})==145
assert [a['06_p_'+k]['intact']for k in ('075','h075','090','h090')]==['1','1','0','0']
assert a['06_p_090']['big']=='840' and a['06_p_090']['second']=='829'
assert a['06_p_075']['druse_both']=='1'
assert a['3m011_p_090']['druse_both']=='1'
assert a['3m001_p_090']['n']==a['3m101_p_090']['n']=='1659'
assert a['3m001_p_090']['druse_both']==a['3m101_p_090']['split']=='1'
assert a['01_p_090']['n']==a['04_p_090']['n']=='1665'
s=analyze(np.load(p/'starts/06.npz')['x'])['summary']
assert [x['size']for x in s['grains']]==[22,18]and abs(s['pairs'][0]['angle']-55.33)<.006
for t in ('06_p_075','06_p_090','01_p_090','04_p_090','3m011_p_090'):
    z=json.loads((p/'inverse'/t/'summary.json').read_text())
    assert z['checks']==437 and z['body_matched'] and z['impulse_matches']==160
    q=np.load(p/'frames'/(t+'.npz'))['x']
    assert q.shape==(161,int(a[t]['n']),3)
    assert np.max(abs(q[0]-np.load(p/'starts'/(t.split('_')[0]+'.npz'))['x']))<1e-5
    case=p/('alternative' if t.endswith('075')else 'cases')/(t+'.npz')
    assert np.max(abs(q[-1]-np.load(case)['bx']))<1e-5
for t,expect in [('06_p_075',5.4),('3m011_p_090',9.268)]:
    with (p/'flux'/t/(t+'_steps.csv')).open()as fh:
        assert next(float(k['t'])for k in csv.DictReader(fh)if float(k['P_rel'])<=0)==expect
print('Groups, controls, measured flux, frames and reverse checks OK')
