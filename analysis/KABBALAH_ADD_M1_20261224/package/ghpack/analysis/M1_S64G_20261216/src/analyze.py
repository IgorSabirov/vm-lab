"""Paired-event observables. Keep tiny signed increments separate from the clock."""
from pathlib import Path
import numpy as np, json, csv
from decimal import Decimal
root=Path(__file__).resolve().parents[1]
data=root/'data'
def read(tag,kind='events'):
    return np.loadtxt(data/(tag+'_'+kind+'.csv'),skiprows=1,delimiter=',')
def events(tag):
    a=read(tag).reshape(64,7,6)
    assert np.isfinite(a).all() and (np.diff(a[:,:,2],axis=0)>0).all()
    assert (a[:,:,0]==np.arange(1,65)[:,None]).all()
    assert (a[:,:,1]==np.arange(1,8)).all()
    assert a[:,:,4].min()>0
    return a
def delta(tag):return events(tag)[:,:,3]*1e15
def diff(x):return np.diff(x,axis=0,prepend=0.)
def rms(x):return np.sqrt(np.mean(x*x))
def blocks(x):return np.sqrt(np.mean(x.reshape(8,8,7)**2,axis=(1,2)))
def peak(x):
    k,j=np.unravel_index(abs(x).argmax(),x.shape)
    return dict(cycle=int(k+1),meter=int(j+1),signed_fs=float(x[k,j]))
def main():
    zero=events('zero')
    a=events('physical')
    d0=delta('zero'); d=delta('physical')-d0
    dp=diff(d)
    s=delta('static');o=delta('off')
    c=delta('coarse')
    r=np.loadtxt(root/'inputs/first.csv',delimiter=',',skiprows=1)
    assert not d0.any() and np.max(abs(d[0]-r[:,3]))<.01
    assert np.all(events('static')[31,:,2]<18.5) and np.all(events('static')[32,:,2]>18.5)
    assert np.max(abs(o[:32]-s[:32]))<1e-5
    assert np.max(abs(np.cumsum(dp,axis=0)-d))<2e-12
    en=read('physical','state');ez=read('zero','state')
    assert np.allclose(en[:,1],ez[:,1],rtol=1.e-12,atol=0)  # parallel reduction, CSV precision
    summary=dict(peak=peak(d),peak_interval=peak(dp),first_rms_fs=rms(d[0]),last_rms_fs=rms(d[-1]),
        rms32_fs=rms(d[31]),rms64_without_common_phase_fs=np.std(d[-1]),
        start_abs_error_fs=np.max(abs(d[0]-r[:,3])),grid_max_fs=np.max(abs(d-c)),grid_rms_fs=rms(d-c),
        grid_interval_max_fs=np.max(abs(diff(d-c))),grid_abs_clock_max_s=np.max(abs(a[:,:,2]-events('coarse')[:,:,2])),
        dynamic_self_max_fs=np.max(abs(s-c)),max_history_reread_difference_fs=np.max(abs(s-o)),
        E0_J=float(json.loads((data/'force_test.json').read_text())['E0_J']),
        sampled_max_cross_fraction=np.max(abs(en[:,2]))/en[0,1],
        max_free_energy_drift_fraction=np.max(abs(en[:,1]/en[0,1]-1)),
        last_energy_sample_s=en[-1,0],max_zero_fs=np.max(abs(d0)),
        last_physical_s=a[-1,:,2].max(),common_clock_shift_64_us=((a[-1,:,2]-zero[-1,:,2])*1e6).tolist())
    print(json.dumps(summary,indent=2))
    (data/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    with (data/'blocks.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['first','last','tick_rms_fs','period_rms_fs','static_tick_rms_fs','static_period_rms_fs','off_tick_rms_fs','off_period_rms_fs','grid_error_rms_fs','zero_fs'])
        for j,row in enumerate(zip(*[blocks(x) for x in [d,dp,s,diff(s),o,diff(o),d-c,d0]])):
            w.writerow([1+8*j,8+8*j,*['%.10g'%v for v in row]])
    with (root/'M1_S64G.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['tick','meter','A0_s','S0_s','AG_s','SG_reconstructed_s','A_minus_S_0_fs','A_minus_S_G_fs','gravity_fs','period_gravity_fs','coarse_gravity_fs','static_gravity_fs','off_gravity_fs'])
        for k in range(64):
            for j in range(7):
                t=Decimal(str(a[k,j,2]))
                # Displays the paired difference. Absolute trajectory precision is lower.
                ts=t-Decimal(str(a[k,j,3]))
                w.writerow([k+1,j+1,zero[k,j,2],zero[k,j,2],t,ts,0,*['%.12g'%v[k,j] for v in [d,d,dp,c,s,o]]])
if __name__=='__main__':main()
