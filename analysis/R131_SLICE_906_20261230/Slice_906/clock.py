"""Paired background substitutions and exact finite Shapley allocations.
GPL-3.0-or-later. Run after slice.py, taking its output directory as the last argument.
"""
import os,sys,tempfile,subprocess,csv,itertools
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.interpolate import CubicSpline
src=Path(sys.argv[1]).resolve()/'Nu_906'
out=Path(sys.argv[2]).resolve()
tmp=tempfile.TemporaryDirectory()
work=Path(tmp.name)/'work'
subprocess.run([sys.executable,'-B',src/'prepare.py',work],check=True)
os.chdir(work)
sys.path[:0]=[str(src),str(work)]
import core as C
from scan import loadcurves
T,d=loadcurves(src/'results/weak.npz')
def emit(label,rows):
    with (out/(label+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def alloc(cube,orders):
    eff=np.zeros((3,3))
    for order in orders:
        j=0
        for i in order:
            nxt=j|1<<i
            eff[i]+=cube[nxt]-cube[j]
            j=nxt
    eff/=len(orders)
    assert np.max(abs(eff.sum(axis=0)-cube[7]+cube[0]))<1e-7
    return eff
allorders=list(itertools.permutations(range(3)))
blocks=[p for p in allorders if p[1]!=2]
def swap(task):
    a,b,q,scheme,n=task
    tag=dict(src=a,dst=b,q=q,scheme=scheme,n=n)
    names=(a,b)
    # x=ln(T0/T). A history provides dt/dx for every rate. Swap just the
    # baryon density by a multiplicative ratio of separately solved backgrounds.
    tt=C.temperatures(n)
    rho=[3*C.grid(tt,m,q,1)[2] for m in names]
    x0=np.linspace(0,C.XEND,len(T))
    xf=np.linspace(0,C.XEND,n)
    assert (n-1)%(len(T)-1)==0
    def table(m,k):
        return np.exp(CubicSpline(x0,np.log(d[m][k]))(xf))
    tables={(i,k):table(m,k) for i,m in enumerate(names) for k in ['electron','spec']}
    cube={};raw=[];rows=[]
    for i,j,k in itertools.product(range(2),repeat=3):
        s=names[i]
        lo,hi=[C.solve(s,q=q,scheme=scheme,weak=tables[k,f],rho=rho[j]-rho[i])[:3] for f in ['electron','spec']]
        l=C.delta(hi,lo)
        cube[i+2*j+4*k]=np.stack([l,1e6*np.log(hi),1e6*np.log(lo)],axis=0)
        raw.append(dict(**tag,clock=s,density=names[j],rates=names[k],**C.vec(lo,'electron_'),**C.vec(hi,'spec_'),**C.vec(l,'shape_')))
    for idx,stage in enumerate(['shape','spec','electron']):
        box={key:val[idx]for key,val in cube.items()}
        for avg,order in [('background_block',blocks),('all',allorders)]:
            clk,rh,table=alloc(box,order)
            total=box[7]-box[0]
            if avg=='background_block':
                bg=(box[3]-box[0]+box[7]-box[4])/2
                assert np.max(abs(bg-rh-clk))<1e-7
            for ii,ch in enumerate(C.CH):
                rows.append(dict(**tag,stage=stage,averaging=avg,channel=ch,total=total[ii],time=clk[ii],density=rh[ii],
                  history=clk[ii]+rh[ii],rates=table[ii],closure=total[ii]-clk[ii]-rh[ii]-table[ii]))
    return raw,rows
def reactions(m):
    z=np.load(out/(m+'_rates.npz'))
    fields=['nu','anti_capture','beta']
    if not np.allclose(sum(z[f] for f in fields),z['live'],rtol=1e-10,atol=1e-14):raise ArithmeticError()
    rows=[];raw=[]
    for q,scheme in [(800,'A'),(1600,'A'),(3200,'A'),(3200,'R')]:
        tag=dict(name=m,q=q,scheme=scheme)
        box={}
        for i in range(8):
            v=z['base'].copy()
            for j,k in enumerate(fields):
                if i&(1<<j):v+=z[k]
            uv=C.solve(m,q=q,scheme=scheme,weak=np.maximum(v,1e-25))[:3]
            if i==0:ref=uv
            box[i]=C.delta(uv,ref)
            raw.append(dict(**tag,mask=i,**C.vec(uv),**C.vec(box[i],'shift_')))
        for avg,orders in [('all',allorders),('anti_block',[p for p in allorders if p[1]!=0])]:
            allocated=alloc(box,orders)
            for i,k in enumerate(fields):
                rows.append(dict(**tag,averaging=avg,group=k,**C.vec(allocated[i]),**C.vec(box[7],'sum_')))
    return raw,rows
if __name__=='__main__':
    tasks=[(a,b,q,s,n)for a,b in [('QD','H'),('MH','VQMH_neff'),('QD','H_equal')]
           for q,s,n in [(800,'A',801),(1600,'A',801),(3200,'A',801),(3200,'R',801),(3200,'A',1601),(3200,'A',3201)]]
    with ProcessPoolExecutor(int(os.environ.get('JOBS',3))) as pool:
        for f,inputs,files in [(swap,tasks,('clock_raw','clock')),(reactions,['H','QD'],('reactions_raw','reactions'))]:
            records=list(pool.map(f,inputs))
            for i,label in enumerate(files):emit(label,[r for rec in records for r in rec[i]])
            print(f.__name__,len(records),'ok',flush=True)
