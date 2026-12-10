import csv
import numpy as np
from dynamics import DATA, prepare_cluster, simulate_cluster, strobe, wrap

def cluster_run(step, deltas):
    init,signs,period=prepare_cluster(step)
    results=[]
    for delta in deltas:
        _,_,events=simulate_cluster(init,signs,delta,2400*period,step)
        t,p=strobe(events,1)
        phid=p[0]-p[2]
        phib=p[2]
        intervals=np.diff(t)
        tail=400
        period_a=intervals[-tail:].mean()
        phase_b=np.median(wrap(phib[-tail:]))
        rel_d=wrap(np.median(phid[-tail:]))
        if delta==0:
            control_b,control_period=phase_b,period_a
        fname=f'captured_{delta:g}_{step:g}.npz'
        np.savez_compressed(DATA/fname,t=t,d_rel_b=phid,b_rel_a=phib,ticks_d=events[0],ticks_a=events[1],ticks_b=events[2])
        bounded = np.ptp(phid[-tail:])*360 < .001
        # Interpolate descending crossings of successive whole turns from the first strobe.
        turns = phid-phid[0]
        crosses = []
        for winding in range(1, int(-np.min(turns))+1):
            idx = np.flatnonzero((turns[:-1] > -winding) & (turns[1:] <= -winding))
            if idx.size:
                j=idx[0]
                crosses.append(j + (-winding-turns[j])/(turns[j+1]-turns[j]))
        late_crosses=[x for x in crosses if x>400]
        slip_interval = np.mean(np.diff(late_crosses)) if len(late_crosses)>1 else ''
        results.append(dict(delta=delta,h=step,cycles=len(t),period_A=period_a,
                            delta_period_A=period_a-control_period,
                            phase_B_A_cycles=phase_b,delta_B_A_degrees=360*wrap(phase_b-control_b),
                            locked_last400=bool(bounded),phase_D_B_degrees=360*rel_d if bounded else '',
                            mean_cycles_per_lost_turn=slip_interval,
                            D_B_range_last400_deg=360*np.ptp(phid[-tail:]),
                            D_B_slopes_last400=(phid[-1]-phid[-tail])/(tail-1),
                            B_A_range_last400_deg=360*np.ptp(phib[-tail:]),
                            D_B_change_cycles=phid[-1]-phid[0],
                            initial_drift_corrected_winding=int(np.rint(phid[-1]-phid[0]))))
    return results

if __name__=='__main__':
    all_rows=[]
    for h,ds in [(.05,[0,-.02,-.01,-.005,-.001,.001,.005,.01,.02,.05]),(.025,[0,-.01,.01]),(.0125,[0,-.01,.01])]:
        all_rows.extend(cluster_run(h,ds))
    with (DATA/'captured_summary.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=all_rows[0])
        writer.writeheader()
        writer.writerows(all_rows)
    for r in all_rows:
        print(' '.join(str(r[k]) for k in ('h','delta','phase_D_B_degrees','delta_B_A_degrees','D_B_range_last400_deg','delta_period_A','D_B_change_cycles')))
