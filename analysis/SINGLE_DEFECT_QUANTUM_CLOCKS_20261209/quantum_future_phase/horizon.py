"""Average over an unspecified future time, or require two phase checks."""
import csv
import json
from pathlib import Path
import numpy as np
from closed_future import (Clocks, marker_state, phase_pair_seed, triad_seed, window,
                           response, unitary, matrix_sqrt, save)

def averaged_terminal(m,effect,low=None,high=None):
    e=m.energy
    gaps=e[:,None]-e[None,:]
    if low is None:
        # Keep every matrix element inside an exactly degenerate energy eigenspace.
        weight=(abs(gaps)<1e-10)
    else:
        weight=np.exp(1j*gaps*(low+high)/2)*np.sinc(gaps*(high-low)/(2*np.pi))
    return m.U @ ((m.U.conj().T@effect@m.U)*weight) @ m.U.conj().T


def main():
    m=Clocks(levels=5);numbers=np.indices((2,2,m.levels)).reshape(3,-1)
    q=numbers.sum(axis=0)
    rho=marker_state(m,q,np.kron(phase_pair_seed(2),np.eye(m.levels)),'internal_marker')
    times=[float(r['g_t']) for r in csv.DictReader(open('signed_returns.csv')) if r['angle_deg']=='-30' and r['match'] in ('1','2')]
    seed=triad_seed(numbers,768)
    E=window(seed,q,np.pi/4)
    finite=averaged_terminal(m,E,3.5,8.)
    infinite=averaged_terminal(m,E)
    assert np.linalg.norm(infinite@m.H-m.H@infinite)<1e-11
    # In the interaction picture these effects are at reference time zero.
    tmidpoints=3.5+(np.arange(1800)+.5)*(8.-3.5)/1800
    approx=sum(unitary(m,t).conj().T@E@unitary(m,t) for t in tmidpoints)/len(tmidpoints)
    assert np.max(abs(approx-finite))<1e-6
    modes=[('uniform_gT_3.5_to_8',0.,finite),('infinite_Cesaro',0.,infinite)]
    out=[]
    def record(model,initial,mode,T,effect):
        for t in times:
            free=response(model,initial,t,np.eye(effect.shape[0]),T)[0]
            chi,p,h,_=response(model,initial,t,effect,T,checks=True)
            out.append(dict(horizon=mode,gt_kick=t,chi_free=free,chi_future=chi,magnitude_change_pct=100*(abs(chi/free)-1),
                            pass_probability=p,first_harmonic_conditional_weak=h,levels=model.levels))
    for mode,T,effect in modes:
        record(m,rho,mode,T,effect)
    # A finite-strength intermediate test can populate higher bus levels.
    for levels,points in [(16,192),(24,384)]:
        expanded=Clocks(levels=levels)
        config=np.indices((2,2,levels)).reshape(3,-1)
        charge=config.sum(axis=0)
        initial=marker_state(expanded,charge,np.kron(phase_pair_seed(2),np.eye(levels)),'internal_marker')
        end=window(triad_seed(config,points),charge,np.pi/4)
        root=matrix_sqrt(end)
        u=unitary(expanded,1.)
        two=root@u.conj().T@end@u@root
        record(expanded,initial,'pass_at_4_and_5',4.,two)
    assert max(abs(out[-2+i]['chi_future']-out[-4+i]['chi_future']) for i in range(2))<5e-5
    save('horizons.csv',out)
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
