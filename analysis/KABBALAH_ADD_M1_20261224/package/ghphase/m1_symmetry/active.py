"""Shoot a running synchronous orbit, then linearize its one-period map externally."""
import ctypes
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from scipy.linalg import block_diag
from scipy.optimize import root
from model import OUT, EVEN, ODD

base=Path(__file__).resolve().parent
scale=np.r_[.001,np.full(7,.7),.012,np.full(7,8.)]
odd=block_diag(ODD,ODD)
even=block_diag(EVEN,EVEN)

def symmetric(z):
    return np.r_[z[0],np.full(7,z[1]),z[2],np.zeros(7)]*scale

with TemporaryDirectory() as tmp:
    path=Path(tmp)/'active.so'
    subprocess.run(['g++','-std=c++17','-O3','-fPIC','-shared',str(base/'active.cpp'),'-o',str(path)],check=True)
    lib=ctypes.CDLL(str(path))
    ptr=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
    lib.trajectory.argtypes=[ptr,ctypes.c_double,ctypes.c_int,ctypes.c_int,ctypes.c_double,ptr]
    lib.trajectory.restype=None
    def flow(y,t,grid,frames=1,delta=0.):
        assert grid%frames==0
        out=np.empty((frames+1,16))
        lib.trajectory(np.ascontiguousarray(y),t,grid,grid//frames,delta,out)
        return out
    trial=flow(symmetric([0,1,0]),70.,280000,14000)
    peaks=np.flatnonzero((trial[:-1,9]>0)&(trial[1:,9]<=0))
    t_est=np.mean(np.diff(peaks[-9:]))*.005
    start=trial[peaks[-1]]/scale
    z=np.r_[start[[0,1,8]],t_est]
    summary=[];multipliers=[]
    for grid,eps in ((4096,2e-5),(8192,1e-5),(16384,5e-6),(32768,5e-6)):
        def closure(z):
            y0=symmetric(z)
            return ((flow(y0,z[3],grid)[-1]-y0)/scale)[[0,1,8,9]]
        solution=root(closure,z,tol=3e-11)
        z=solution.x
        assert max(abs(closure(z)))<5e-10 and z[1]>.2 and .4<z[3]<.8
        initial=symmetric(z)
        path=flow(initial,z[3],grid,128)
        columns=[]
        for direction in np.eye(16):
            shift=eps*scale*direction
            columns.append((flow(initial+shift,z[3],grid,128)-flow(initial-shift,z[3],grid,128))/(2*eps*scale))
        mats=np.stack(columns,axis=-1)
        end=mats[-1]
        odd_block=odd.T@end@odd
        vals=np.linalg.eigvals(odd_block)
        for parity,block in [('even',even),('odd',odd)]:
            for v in np.linalg.eigvals(block.T@end@block):
                multipliers.append(dict(grid=grid,parity=parity,re=v.real,im=v.imag,modulus=abs(v)))
        summary.append(dict(grid=grid,epsilon=eps,period=z[3],f_Hz=1/z[3],theta_turn=initial[1],
                            peak_to_peak_x_m=np.ptp(path[:,0]),closure=max(abs(closure(z))),
                            even_from_odd=np.linalg.norm(even.T@end@odd,2),
                            max_board_from_odd=np.max(np.linalg.norm(mats[:,0,:]@odd,axis=1)),
                            min_odd_mod=min(abs(vals)),max_odd_mod=max(abs(vals)),
                            neutral_error=min(abs(np.linalg.eigvals(end)-1))))
    assert summary[-1]['max_board_from_odd']<2e-7
    assert abs(summary[-1]['f_Hz']-summary[-2]['f_Hz'])<1e-7
    pd.DataFrame(summary).to_csv(OUT/'active_orbit.csv',index=False)
    pd.DataFrame(multipliers).to_csv(OUT/'floquet.csv',index=False)
    print(pd.DataFrame(summary).to_string(index=False))

    # Step detuning at the prepared turning point; paired +/- impulses isolate the linear odd response.
    # t = 0 is the same initial orbit phase for all trials, including the symmetric control.
    detunings=np.r_[0.,np.geomspace(1e-6,1e-3,13)]
    direction=np.zeros(16)
    direction[3],direction[6]=1/np.sqrt(2),-1/np.sqrt(2)
    records=[]
    for eps in (2e-5,1e-5):
        for delta in detunings:
            signs=[]
            for sign in (-1.,1.):
                up=flow(initial+eps*direction,z[3],32768,256,sign*delta)[:,0]
                down=flow(initial-eps*direction,z[3],32768,256,sign*delta)[:,0]
                signs.append((up-down)/(2*eps))
            rms=np.sqrt(np.trapezoid(signs[1]**2,dx=1/256))
            records.append(dict(delta=delta,epsilon_rad=eps,rms_m_per_rad=rms,
                                swap_sum_max_m_per_rad=np.max(np.abs(signs[0]+signs[1]))))
    trials=pd.DataFrame(records)
    trials.to_csv(OUT/'active_odd_pulse.csv',index=False)
    part=trials[(trials.epsilon_rad==1e-5)&(trials.delta>=1e-6)&(trials.delta<=1.01e-4)]
    slope=np.polyfit(np.log(part.delta),np.log(part.rms_m_per_rad),1)[0]
    assert abs(slope-1)<.005
    print('Odd-to-board pulse response, detuning exponent:',slope)
