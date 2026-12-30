"""Paired summaries of the forward selections and finite backward validations."""
from pathlib import Path
from collections import Counter
import csv, os, numpy as np
os.chdir(Path(__file__).resolve().parent)
read=lambda name:list(csv.DictReader(open(name)))
data=read('measures.csv')
assert len(data)==96*20
def take(h,s,mode='active'):
    q=[r for r in data if float(r['step'])==h and float(r['sigma'])==s and r['mode']==mode]
    assert [int(r['id']) for r in q]==list(range(96))
    return q
def f(q,k):return np.array([float(r[k]) for r in q])
def b(q,k):return np.array([r[k+'_branch'] for r in q])
def counts(q,k):
    c=Counter(b(q,k))
    return [c[v] for v in ('near','opposed','unsettled','passive')]
steps=[.05,.025,.0125];sigmas=[.048,.012,.004,0.]
with open('summary.csv','w') as out:
    w=csv.writer(out);w.writerow(['step','mode','sigma','stage','near','opposed','unsettled','passive','median_Rlag','median_abs_domega','max_energy','median_mag'])
    for h in steps:
        for mode in (['active','free','passive'] if h==.05 else ['active']):
            for s in sigmas:
                q=take(h,s,mode)
                for k in ('first','clean','restored'):
                    w.writerow([h,mode,s,k,*counts(q,k),np.median(f(q,k+'_Rlag')),np.median(abs(f(q,k+'_omega1')-f(q,k+'_omega2'))),max(f(q,k+'_energy')),np.median(f(q,k+'_mean_mag'))])
with open('pairs.csv','w') as out:
    w=csv.writer(out)
    w.writerow(['step','sigma_from','sigma_to','phase','changed','n_near_to_opposed','n_opposed_to_near','n_lost','n_gained','d_capture','bootstrap_lo','bootstrap_hi'])
    # All branch transitions paired by ID. Percentile bootstrap per independent startup.
    rng=np.random.default_rng(802603)
    indexes=rng.integers(0,96,(12000,96))
    for h in steps:
        for s,t in [(.048,.012),(.012,.004),(.004,0.),(.012,0.),(.048,0.)]:
            for k in ('first','clean','restored'):
                a,c=b(take(h,s),k),b(take(h,t),k)
                d=(c!='unsettled').astype(int)-(a!='unsettled').astype(int)
                w.writerow([h,s,t,k,sum(a!=c),sum((a=='near')&(c=='opposed')),sum((c=='near')&(a=='opposed')),sum(d<0),sum(d>0),np.mean(d),*np.quantile(d[indexes].mean(axis=1),[.025,.975])])
with open('convergence.csv','w') as out:
    w=csv.writer(out)
    w.writerow(['step','sigma','local_max_error','min_back','median_back','max_back','exit_count','first_changed_vs_finest','clean_changed_vs_finest','restored_changed_vs_finest','max_abs_clean_omega_error_vs_finest_same_branch'])
    for h in steps:
        for s in sigmas:
            q,r=take(h,s),take(min(steps),s)
            times=f(q,'backward_time')
            keep=b(q,'clean')==b(r,'clean')
            w.writerow([h,s,max(f(q,'local_error')),min(times),np.median(times),max(times),sum(f(q,'exit_index')>0),*[sum(b(q,k)!=b(r,k)) for k in ('first','clean','restored')],max(abs(f(q,'clean_omega')-f(r,'clean_omega'))[keep])])
with open('modes.csv','w') as out:
    w=csv.writer(out)
    w.writerow(['branch','count','median_omega','median_lag','median_mag','median_Rlag','min_omega','max_omega'])
    for branch in ('near','opposed'):
        q=[r for r in take(.0125,0.) if r['first_branch']==branch]
        w.writerow([branch,len(q),*[np.median(f(q,k)) for k in ('first_omega','first_lag','first_mean_mag','first_Rlag')],min(f(q,'first_omega')),max(f(q,'first_omega'))])
