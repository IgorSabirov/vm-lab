"""Run from any directory: python check.py /path/to/zeros657.json."""
import argparse
import json
import hashlib
import mpmath as mp
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import loggamma
from scipy.linalg import eigvalsh

ROOT = Path(__file__).resolve().parent

def ring_eigenvalues(word, phi):
    active = np.asarray(word)
    U = np.diag(np.ones(len(word)-1), 1).astype(complex)
    U[-1, 0] = np.exp(1j*phi)
    B = active[:, None]*(U-np.eye(len(word)))*active[None, :]
    return eigvalsh(B@B.conj().T)

def path_prediction(word):
    n = len(word)
    # Open the circle at an inactive site.
    start = word.index(0)
    linear = word[start+1:]+word[:start+1]
    values = [0.]*word.count(0)
    run = 0
    for flag in linear:
        if flag:
            run += 1
        elif run:
            angles = np.pi*np.arange(1, 2*run, 2)/(2*run+1)
            values.extend(2-2*np.cos(angles))
            run = 0
    return np.sort(values)

def smooth(t):
    return t/(2*np.pi)*(np.log(t/(2*np.pi))-1)+7/8

def theta_count(t):
    return 1+(loggamma(.25+.5j*t).imag-.5*t*np.log(np.pi))/np.pi

def stats(s):
    return dict(gaps=len(s), mean=np.mean(s), variance=np.var(s),
                rms_two_step=np.sqrt(np.mean((s[:-1]+s[1:]-2)**2)),
                max_two_step=np.max(np.abs(s[:-1]+s[1:]-2)))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('zero_json', type=Path)
    source=ap.parse_args().zero_json.read_bytes()
    digest=hashlib.sha256(source).hexdigest()
    if digest!='c3ea7085b25c16caafb43db250efefd171b627a34c3097498027751226d61c28':
        raise ValueError('Use the pinned R141 file listed in README.md.')
    roots=json.loads(source)['roots']
    t = np.array([float(r['gamma']) for r in roots])
    assert len(t)==657 and np.all(np.diff(t)>0)
    assert [r['n'] for r in roots] == list(range(1,len(t)+1))
    assert int(mp.nzeros(t[-1]+.001))==len(t)
    z = theta_count(t)
    s = np.diff(z)
    midpoint = .5*(t[1:]+t[:-1])
    approx = np.diff(t)*np.log(midpoint/(2*np.pi))/(2*np.pi)
    pd.DataFrame(dict(n=np.arange(1,len(t)), gamma_left=t[:-1], gamma_right=t[1:],
                      gap=np.diff(t), local_midpoint=2*np.pi/np.log(midpoint/(2*np.pi)),
                      s_midpoint=approx, s_theta=s)).to_csv(ROOT/'zero_gaps.csv',index=False)
    counts = []
    for T in (20,50,100,1000):
        counts.append((T,sum(t<T),smooth(T)+1/8,smooth(T),theta_count(T),sum(t<T)-theta_count(T)))
    pd.DataFrame(counts,columns=['T','N','BK','RVM_smooth','1+theta/pi','S']).to_csv(ROOT/'counts.csv',index=False)
    rows = [{'sample':j,'method':label,**stats(arr)} for label,v in [('theta',s),('midpoint',approx)]
            for j,arr in [('first12',v[:11]),('all657',v),('last328',v[-327:])]]
    pd.DataFrame(rows).to_csv(ROOT/'zero_summary.csv',index=False)
    mixed_max = 0.
    mixed_count = 0
    for n in range(3,9):
        for word in product((0,1),repeat=n):
            if all(word):
                continue
            target = path_prediction(word)
            for phi in (0.,np.pi/4,np.pi/2,np.pi,.913):
                mixed_max=max(mixed_max,np.max(np.abs(ring_eigenvalues(word,phi)-target)))
                mixed_count+=1
    ring_rows=[]
    max_energy=0.
    max_unfold=0.
    max_moment=0.
    for n in (6,17,64,127):
        for phi in (0.,np.pi/6,np.pi/4,np.pi/2,.87*np.pi,np.pi,1.83*np.pi):
            th=(2*np.pi*np.arange(n)+phi)/n
            target=np.sort(4*np.sin(th/2)**2)
            numerical=ring_eigenvalues([1]*n,phi)
            # Direct spectral trace compared to the winding selection rule.
            for m in (1,n-1,n,n+1,2*n):
                u=np.clip(1-numerical/2,-1,1)
                trace=np.cos(m*np.arccos(u)).sum()
                expected=0. if m%n else n*np.cos(m*phi/n)
                max_moment=max(max_moment,abs(trace-expected))
            max_energy=max(max_energy,np.max(abs(numerical-target)))
            # Unfold algebraically at exact band edges to avoid sqrt(epsilon)
            # amplification from inverting a numerical eigenvalue there.
            y=np.sort(n*np.abs(np.angle(np.exp(1j*th)))/np.pi)
            gaps=np.diff(y)
            a=abs(np.angle(np.exp(1j*phi)))/(2*np.pi)
            g0,g1=2-4*a,4*a
            prediction=np.resize([g0,g1],n-1)
            max_unfold=max(max_unfold,np.max(abs(gaps-prediction)))
            ring_rows.append({'n':n,'phi_over_pi':phi/np.pi,'gap_even':g0,'gap_odd':g1,
                              'sigma_mean':np.sqrt(np.maximum(numerical,0)).mean(),**stats(gaps)})
    pd.DataFrame(ring_rows).to_csv(ROOT/'ring.csv',index=False)
    report={'mixed_cases':mixed_count,'max_mixed_eigen_error':mixed_max,'max_full_eigen_error':max_energy,
            'pinned_input_sha256':digest,'N_just_above_last':len(t),'max_trace_error':max_moment,'max_gap_error':max_unfold,'wigner_gue_variance':3*np.pi/8-1}
    assert max_moment<1e-8
    assert max(max_energy,mixed_max,max_unfold)<2e-12
    assert np.allclose(np.array(counts)[:,1],[1,10,29,649])
    (ROOT/'checks.json').write_text(json.dumps(report,indent=2)+'\n')
    print(pd.DataFrame(counts).round(6));print(pd.DataFrame(rows).round(6));print(report)
if __name__=='__main__':
    main()
