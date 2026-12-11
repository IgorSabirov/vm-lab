"""Generate the main runs and convergence controls from the FCC spectra."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess
import gzip
import shutil
import csv
import os
from spectrum import path

P=0.01
cases=[]
for m in (1., 1.+.1576/.12, .25):
    for n,h,k,dt,seed,p,g,kick,label in [
        (64,32,220,.01,1,P,.12,.20,'main'),
        (64,8,220,.01,1,P,.12,.20,'thickness'),
        (64,32,220,.005,1,P,.12,.20,'halfstep'),
        (64,32,360,.01,1,P,.12,.20,'order'),
        (80,32,220,.01,1,P,.12,.20,'width'),
        (64,32,220,.01,2,P,.12,.20,'seed'),
        (64,32,220,.01,1,4*P,.12,.20,'power4'),
        (64,32,220,.01,1,P,.12,0.,'no_impulse'),
        (64,32,220,.01,1,P,.06,.20,'loss_half'),
        (64,32,220,.01,1,P,.24,.20,'loss_double'),
    ]: cases.append((label,n,h,m,k,dt,seed,p,g,kick))
def filename(c):
    return 'data/'+c[0]+f'_m{c[3]:.6f}.csv'
def run(c):
    label,n,h,m,k,dt,seed,p,g,kick=c
    target=filename(c)
    subprocess.run(['./pump',str(path(n,h,m,k)),target,str(dt),'1400','700',str(g),str(p),str(seed),str(kick)],check=True)
    with open(target,'rb') as fi,gzip.GzipFile(target+'.gz','wb',mtime=0) as fo:
        shutil.copyfileobj(fi,fo)
    os.unlink(target)
if __name__=='__main__':
    with ThreadPoolExecutor(4) as pool: list(pool.map(run,cases))
    with open('data/cases.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['label','N','H','mass','lanczos','dt','seed','P','gamma','kick','trace'])
        for c in cases:w.writerow([*c,filename(c)+'.gz'])
