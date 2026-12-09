"""Entropy, mutual information, and relative-entropy relaxation for quantum van der Pol clocks."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.sparse.linalg import expm_multiply
from scipy.optimize import brentq
from open_model import build
from closed_entropy import save_csv

def solve(n,rate):
    L,rows,cols,ss,num,coh,total=build(n,rate)
    dim=n*n
    total=total.round().astype(int)
    v0=ss*np.exp(-1j*np.pi/3*(num[rows]-num[cols]))
    groups=[np.flatnonzero(total==i) for i in np.unique(total)]
    mat=lambda v: unpack(v,dim,rows,cols)
    blocks=lambda r:[r[np.ix_(k,k)] for k in groups]
    pi=mat(ss)
    def log_blocks(r,floor):
        result=[]
        for rb in blocks(r):
            w,U=np.linalg.eigh((rb+rb.conj().T)/2.)
            assert w[0]>-1e-13
            result.append((U*np.log2(np.maximum(w,floor)))@U.conj().T)
        return result
    logss=log_blocks(pi,1e-24)
    logss_alt=log_blocks(pi,1e-16)
    def expectation(der,logs):
        return float(sum(np.trace(rb@lb).real for rb,lb in zip(blocks(der),logs)))
    def obs(v,check=False):
        r=mat(v); der=mat(L@v)
        logs=log_blocks(r,1e-24)
        S=-expectation(r,logs)
        D=-S-expectation(r,logss)
        rate_D=expectation(der,[lp-lr for lp,lr in zip(logss,logs)])
        if check:
            logs_alt=log_blocks(r,1e-16)
            d_al=expectation(r,[lr-lp for lp,lr in zip(logss_alt,logs_alt)])
            assert abs(d_al-D)<1e-11
        p=r.diagonal().real.reshape(n,n)
        sa,sb=[-sum(q[q>0]*np.log2(q[q>0])) for q in (p.sum(axis=0),p.sum(axis=1))]
        return dict(S_AB=S,S_A=float(sa),S_B=float(sb),I_AB=float(sa+sb-S),D=D,sigma=rate_D)
    timebase=np.linspace(0,4,161)
    V=expm_multiply(L,v0,start=0,stop=timebase[-1],num=len(timebase))
    v_at=lambda t:expm_multiply(t*L,v0)
    # Load the measured time of 90% restoration of complex phase correlation.
    old=next(r for r in json.loads(Path('oscillators.json').read_text()) if r['levels']==n and r['common_rate']==rate)
    tphase=old['recovered_90pct']
    output=[]
    for i,(t,v) in enumerate(zip(timebase,V)):
        item=obs(v,check=(i%20==0))
        output.append(dict(levels=n,Gamma=rate,kappa1_t=t,**item))
    d0=output[0]['D']
    assert np.max(np.diff([r['D'] for r in output]))<1e-11
    assert min(r['sigma'] for r in output)>-1e-10
    steady=obs(ss)
    assert abs(steady['D'])<1e-12 and abs(steady['S_AB']-output[0]['S_AB'])<1e-10
    special=dict(levels=n,Gamma=rate,steady=steady,after_kick=output[0])
    if rate:
        td=brentq(lambda t:obs(v_at(t))['D']-.1*d0,0,1.8)
        phase=obs(v_at(tphase),check=True)
        special.update(t_phase=tphase,at_phase_recovery=phase,t_D90=td,
                       fraction_D_lost_at_phase_recovery=1-phase['D']/d0)
        t=.1;h=1.e-5
        centered=(obs(v_at(t-h))['D']-obs(v_at(t+h))['D'])/(2*h)
        assert abs(centered-obs(v_at(t))['sigma'])<1e-7
    return output,special
def unpack(v,d,rows,cols):
    r=np.zeros((d,d),complex);r[rows,cols]=v;return r
if __name__=="__main__":
    allrows=[];key=[]
    for n,rate in [(7,4.),(9,4.),(11,4.),(13,4.),(11,0.)]:
        data,summary=solve(n,rate)
        allrows+=data;key.append(summary)
    save_csv('open_series.csv',allrows)
    Path('open_summary.json').write_text(json.dumps(key,indent=2))
    print(json.dumps(key[-2:],indent=2))
