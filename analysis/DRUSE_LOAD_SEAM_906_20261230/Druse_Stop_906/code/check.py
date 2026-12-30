"""Consistency checks plus small, deterministic tests of the passive event counter."""
import csv,json,sys
from pathlib import Path
import numpy as np
from episodes import ROOT,record
from observe import tags
def events_test():
    q=np.zeros((641,100),dtype=int)
    def check(expect):
        r,_=record(q)
        assert tuple(r[k]for k in ('D','G','found','never_lost'))==expect,r
    check((0,0,0,1))
    q[10:30,50:]=1;check((0,0,0,0))
    q[10:31,50:]=1;check((1,1,1,0))
    q[120:,50:]=1;check((2,1,0,0))
    q[300:]=0;check((2,2,1,0))
    q[450:,50:]=1;q[552:]=0;check((3,3,0,0))
    q[552:]=1;q[552:,:50]=0;q[625:]=0;check((3,2,0,0))
    q[:]=0;q[10:60,80:]=1;q[60:,95:]=1
    # 95% mass survives but only 75% of the second fragment.
    check((1,0,0,0))
    print('No event, short gap, missing material, recurrence and censored tail OK')
def rows(name):
    with (ROOT/name).open()as f:return list(csv.DictReader(f))
def main():
    for half in [False,True]:
        r='tables_half/' if half else 'tables/'
        folder='half' if half else 'paths'
        data=rows(r+'cases.csv')
        expected=[g+'_3m000_'+s for g in ['free','box']for s in 'pm']if half else list(tags())
        assert len(data)==len(expected) and set(row['tag'] for row in data)==set(expected)
        obs=rows(r+'obs.csv')
        assert len(obs)==12*len(data)
        for row in data:
            t=row['tag']
            with np.load(ROOT/folder/(t+'.npz'))as z:
                L=z['lab'][:,0];dt=float(z['dt']);x=z['x'];v=z['v'];E=z['energy']
                assert L.shape==(641,1672)and dt==(.002 if half else .004)
                assert np.isfinite(x).all()and np.isfinite(v).all()and np.ptp(E)<.004
            if half:
                with np.load(ROOT/'paths'/(t+'.npz'))as orig:
                    assert np.array_equal(orig['x'][0],x[0])and np.array_equal(orig['v'][0],v[0])
            info,ev=record(L)
            for k in ('raw','D','G','rebreak','held','found','min1','max2','final1','final2','last38_min'):
                assert int(row[k])==info[k],(t,k)
            assert info['G']<=info['D']<=info['G']+1
            late=[k for k in obs if k['tag']==t and float(k['t'])>=115.2]
            assert len(late)==9 and all(float(k['t'])==round(115.2+4.8*j,1)for j,k in enumerate(late))
            assert int(row['held_druse'])==int(info['held'] and all(int(k['orient'])>=2 for k in late))
            assert int(row['stable_found'])<=int(row['stable_druse'])<=int(row['held_druse'])
        assert sum(int(row['D'])for row in data)==len(rows(r+'events.csv'))
    assert len(rows('tables/meetings.csv'))==len(rows('tables/events.csv'))
    ref=rows('tables_refine/cases.csv')
    assert set(a['tag']for a in ref)==set(a['tag']for a in rows('tables/cases.csv') if a['group']=='box'and int(a['D']))
    for r in ref:
        with np.load(ROOT/'paths'/(r['tag']+'.npz'))as a,np.load(ROOT/'refine'/(r['tag']+'.npz'))as b:
            assert np.array_equal(a['x'][0],b['x'][0])and np.array_equal(a['v'][0],b['v'][0])
            assert float(b['dt'])==.002 and np.ptp(b['energy'])<.004
            state,_=record(b['lab'][:,0])
            assert all(int(r[k])==state[k]for k in ('D','G','held','found'))
    assert len(rows('tables/both.csv'))==16
    for q in rows('tables/seam.csv'):
        assert int(q['persistent_new'])<=int(q['final_new'])<=int(q['final_pairs'])
    e=json.loads((ROOT/'echo/summary.json').read_text());assert len(e)==4
    assert all(q['returned']['rms_x']<1e-7 for t,q in e.items()if t.endswith('short'))
    print('68 main paths, 4 initial step controls, refined split cases and echo data OK')
if __name__=='__main__':
    events_test()
    if '--test-only'not in sys.argv:main()
