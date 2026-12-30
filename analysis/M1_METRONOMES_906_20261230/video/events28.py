"""Direct cycle matching. Requires edge28.csv, right.csv, ticks.csv.
Each row corresponds to two successive maxima of the front reference.
Lead is modulo 360 toward the next reference peak. Time accumulation
restarts on any gap and on every change of clip speed.
"""
import csv
import numpy as np
from scipy.signal import find_peaks

clip,dx,S0,u,v=np.loadtxt('input/right.csv',delimiter=',',skiprows=1).T
tick,frame=np.loadtxt('input/ticks.csv',delimiter=',',skiprows=1,dtype=int).T
f,tc,S,lower,upper,old=np.loadtxt('input/edge28.csv',delimiter=',',skiprows=1).T
assert np.all(f==np.rint(30*clip)) and np.all(old==S0) and np.all(np.diff(f)==1)
t=np.interp(f,frame,tick)
B=(u+v)*.5

def apex(y,j):
    l,h,r=y[j-1:j+2]
    return t[j]+.5*(l-r)/(l-2*h+r)*(t[j+1]-t[j]) if 2*h>l+r else t[j]

def center(y,j,level):
    # Midpoint of the two threshold crossings surrounding this peak.
    i=j
    while y[i]>=level: i-=1
    while y[j]>=level: j+=1
    def at(a,b): return t[a]+(level-y[a])*(t[b]-t[a])/(y[b]-y[a])
    return (at(i,i+1)+at(j-1,j))/2

def events(lo,hi,y,threshold):
    # Only use constant-speed segments. No period, peak distance or phase imposed.
    a=np.where((t>=lo)&(t<hi))[0]
    assert np.all(np.diff(frame[lo:hi+1])==frame[lo+1]-frame[lo])
    p=a[find_peaks(B[a],prominence=22)[0]]
    q=a[find_peaks(y[a],prominence=threshold)[0]]
    fronts=np.array([apex(B,i) for i in p])
    tips=np.array([apex(y,i) for i in q])
    typical=np.median(np.diff(fronts))
    last=origin=None
    for k,(l,r) in enumerate(zip(fronts,fronts[1:])):
        tt=r-l
        j=np.flatnonzero((tips>=l)&(tips<r))
        status='ok'
        if not .7*typical<tt<1.3*typical: status='ref_gap'
        elif len(j)==0: status='missing'
        elif len(j)>1: status='multiple'
        elif y[q[j[0]]]>=73: status='clipped'
        base=[lo,k+1,l,r,tt,len(j),status]
        if status!='ok':
            last=origin=None
            yield base+['']*8
            continue
        j=j[0]
        tt28=tips[j]
        ctr=np.array([center(y,q[j],h) for h in (12,20,28,35,42) if h<=threshold])
        lag=tt28-r
        if origin is None:origin=lag
        yield base+[tt28,y[q[j]],360*(-lag)/tt,1000*(lag-origin),
                    '' if last is None else 1000*(lag-last),
                    *np.percentile(360*(r-ctr)/tt,[0,50,100])]
        last=lag

header='start_s index ref_prev_s ref_next_s Tref_s peaks status t28_s extent_px lead_deg cum_delay_ms delta_T_ms cross_min_deg cross_median_deg cross_max_deg'
with open('events28.csv','w',newline='') as fobj, open('audit28.csv','w',newline='') as aux:
    w=csv.writer(fobj); check=csv.writer(aux)
    w.writerow(header.split())
    check.writerow('start_s y_max_exclusive prominence n valid bad peak_min peak_max first_deg last_deg total_ms'.split())
    for lo,hi in [(99,103),(104,132),(133,141)]:
        for height,y in [(260,S),(259,lower),(261,upper)]:
            for threshold in [42,35,28]:
                rows=list(events(lo,hi,y,threshold))
                if height==260 and threshold==42:
                    w.writerows([[round(v,6) if isinstance(v,(np.floating,float)) else v for v in row] for row in rows])
                good=[row for row in rows if row[6]=='ok']
                valid=len(good)
                stats=[lo,height,threshold,len(rows),valid,len(rows)-valid]
                if valid:
                    stats+=[min(row[8] for row in good),max(row[8] for row in good),round(good[0][9],3),round(good[-1][9],3),
                            round(good[-1][10],3) if valid==len(rows) else '']
                check.writerow(stats)
