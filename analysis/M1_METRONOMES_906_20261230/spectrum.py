"""Exploratory readout only. Run with python3 spectrum.py [output-directory]."""
from pathlib import Path
import csv, sys, os, json
import numpy as np
from weave import T

ROOT=Path(__file__).resolve().parent
OUT=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else ROOT/'results'
OUT.mkdir(exist_ok=True,parents=True)
os.chdir(ROOT/'video')
sys.path.insert(0,str(Path.cwd()))
from rhythm import fit,IDs
from unseen import read28

m=np.arange(1,8)
def encode(x):
    if isinstance(x,(float,np.floating)):return format(float(x),'.10f')
    return str(x)
def write(name,head,rows):
    with (OUT/(name+'.csv')).open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(head.split())
        for row in rows:
            assert len(row)==len(head.split())
            w.writerow([encode(x) for x in row])
def spectrum(x):
    n=x.shape[1]
    r=abs(np.exp(1j*x[:,:,None]*m).mean(axis=1))
    i,j=np.triu_indices(n,1)
    alt=(n+2*np.cos((x[:,i]-x[:,j])[:,:,None]*m).sum(1))/(n*n)
    assert np.max(abs(alt-r*r))<1e-12
    return r
def tickphase(t,c):
    j=c.searchsorted(t,side='right')-1
    assert min(j)>=1
    return 2*np.pi*(t-c[j])/(c[j]-c[j-1])
def wrap(x):return np.angle(np.exp(1j*x))
def mechanical():
    samples=[];mins=[];shifts=[];peaks=[]
    for case in ['physical','zero','extended']:
        d=np.load(ROOT/'m1'/(case+'.npz'))
        tc=([d['tick'+str(j)] for j in range(7)] if 'tick0' in d else list(d['times'].T))
        t=tc[3][3:]
        y=np.column_stack([tickphase(t,c) for c in tc])
        phi=np.angle(d['v'][2:]+1j*(2*np.pi/tc[3][1])*d['q'][2:])
        power=1-d['K'][2:,1]/d['K'][2:,0]
        for label,x in [('ticks',y),('state',phi)]:
            a=wrap(x-x[:,3,None])
            r=spectrum(x)
            for k,v in enumerate(r):
                row=[case,label,k+3,t[k],*v,1+v.argmax(),power[k]]
                samples.append(row+list(np.rad2deg(a[k])))
                if 0<k<len(r)-1 and r[k-1,0]>v[0]<r[k+1,0]:mins.append(row)
            for j in range(7):
                if j==3:continue
                h=np.rad2deg(wrap(np.diff(a[:,j])))
                shifts.append([case,label,j,len(h),min(h),max(h),sum(h<0),sum(h>0),h.sum()])
            for column in range(7):
                seq=r[:,column]
                for i in np.flatnonzero((seq[1:-1]>seq[2:])&(seq[1:-1]>seq[:-2]))+1:
                    peaks.append([case,label,i+3,column+1,seq[i]])
    head='case method cycle center_s R1 R2 R3 R4 R5 R6 R7 largest_m Kcommon_fraction'
    write('mechanical',head+' '+' '.join('phi'+str(j)+'_deg' for j in range(7)),samples)
    write('minima',head,mins)
    write('drift','case method id intervals min_deg max_deg negative positive sum_deg',shifts)
    write('peaks','case method cycle m Rm',peaks)
def observed():
    full=[];bounds=[]
    record=json.loads(Path('reference/record.json').read_text())
    for label in ['w','alt']:
        ends,z,_,_,_,_,f0=fit(label,3)
        if label=='w':
            a=np.genfromtxt('reference/angles.csv',delimiter=',',names=True,dtype=None,encoding='utf-8')
            assert np.array_equal(a['id'].reshape(-1,20),np.tile(IDs,(len(ends),1)))
            assert np.array_equal(a['end_s'],np.repeat(ends,len(IDs)))
            z0=(a['Re']+1j*a['Im']).reshape(z.shape)
            assert abs(z-z0/abs(z0)).max()<1e-6
            stored=np.loadtxt('reference/video.csv',delimiter=',',skiprows=1)
            assert np.allclose(abs(z.mean(1)),stored[:,1],atol=1e-8,rtol=0)
        r=spectrum(np.angle(z))
        for i,t in enumerate(ends):full.append([label,t,20,*r[i]])
        for roi in ['S_extended','S_original','S_y259','S_y261']:
            u=read28(ends,f0,roi)
            for k in np.flatnonzero(np.isfinite(u)&(abs(u)>0)):
                Z=z[k].sum()
                P=u[k]/abs(u[k]); length=abs(Z+P)
                bounds.append([label,roi,ends[k],abs(Z)/20,np.angle(P*Z.conjugate(),deg=True),
                               length/21,max(0.,length-11)/32,(length+11)/32])
    k=np.deg2rad(record['weights']['90']['both'][1])*20/19
    u,v=np.deg2rad(record['initial'][-2:])
    ys=[u,v]
    for _ in range(12,223,3):ys.append(T(ys[-2:],k)[1])
    for t,r in zip(range(6,223,3),spectrum(np.array(ys)),strict=True):
        full.append(['Weave',t,20,*r])
    write('video','signal end_s N R1 R2 R3 R4 R5 R6 R7',full)
    write('bounds','signal roi end_s R20 phi28_relative_deg R21 R32_min R32_max',bounds)
    envelope=[]
    for t in sorted(set(s[2] for s in bounds)):
        ss=[s for s in bounds if s[2]==t]
        assert len(ss)==8
        envelope.append([t,min(s[3] for s in ss),max(s[3] for s in ss),min(s[5] for s in ss),
                         max(s[5] for s in ss),max(s[7] for s in ss)])
    write('envelope','end_s minR20 maxR20 minR21 maxR21 upperR32',envelope)
if __name__=='__main__':
    mechanical()
    observed()
