"""Check the principal conclusions against the saved audit results."""
import csv
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parent
def read(name): 
    with (root/name).open() as f:
        return list(csv.DictReader(f))

def verify():
    requested=read('near_boundary.csv')
    assert len(requested)==66
    for row in requested:
        if float(row['delay_P'])==.3316:
            want='minus' if row['control'] in ('fixed','rotation_only') and row['window_P']=='10' else 'plus'
            assert row['final_mode']==want
    finest=[r for r in read('precision_orbits.csv') if int(r['steps'])==19200]
    assert len(finest)==9
    for r in finest:
        assert float(r['neutral_error'])<2e-7 and float(r['residual'])<1e-10
        unstable=r['branch']=='zero' and (float(r['R'])<=85 or int(r['mask'])==4)
        assert (float(r['leading'])>1)==unstable
    rows=read('precision_bounds.csv')
    assert len(rows)==12
    for r in rows: assert float(r['minus_delay'])-float(r['plus_delay'])<2e-6
    for r in read('rotation_example.csv'):
        assert r['final_mode']==('minus' if r['control']=='free' else 'plus')
    arrivals=read('quantum_arrival.csv')
    for r in arrivals:
        if r['cut']=='1': assert np.isnan(float(r['time']))
        assert float(r['max_norm_error'])<1e-12
    fine=[float(r['time']) for r in arrivals if r['cut']=='0' and float(r['threshold'])==1e-6 and r['mesh']=='0.05']
    assert np.allclose(fine,[.006213806,.178316190,.210094270,.983432769],atol=5e-9,rtol=0)
if __name__=='__main__':verify();print('OK')
