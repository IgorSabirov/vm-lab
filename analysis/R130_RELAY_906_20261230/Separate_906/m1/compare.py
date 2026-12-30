"""Seven M1 clocks, nested FCC balls around a common (111) layer.
Time is SI seconds. Three preparations of the support, two clock launches.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
from itertools import product
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import coo_matrix
import csv
out=Path(__file__).resolve().parents[1]/'data'
b=.0086*.027-.019*.025;J=.0086*.027**2+.019*.025**2
m=.12;load=.1576;te=.5661983847500274*.24/(2*np.pi);kap=m/te**2
speed=7.911928892887589
axis=np.array([1.,-1.,0])/np.sqrt(2)
s=np.array([1.006]*3+[1]+[.994]*3)
h=[(1,-1,0),(1,0,-1),(0,1,-1),(-1,1,0),(-1,0,1),(0,-1,1)]
ports=h[::2]+[(0,0,0)]+h[1::2]
def system(R,kind):
    points=[x for x in product(range(-R,R+1),repeat=3) if sum(x)%2==0 and sum(map(abs,x))<=2*R]
    sheet=[x for x in points if sum(x)==0]
    nodes=ports+sorted(set(sheet)-set(ports))+sorted(set(points)-set(sheet))
    N=len(points) if kind=='live' else len(sheet)
    loc={p:i for i,p in enumerate(nodes)}
    ii=[];jj=[];vv=[];edges=0
    for i,x in enumerate(nodes[:N]):
        if kind=='locked':continue
        for a in product([-1,0,1],repeat=3):
            if sum(map(abs,a))!=2:continue
            j=loc.get(tuple(c+d for c,d in zip(x,a)),-1)
            if j<=i or (j>=N and kind=='flat'):continue
            for k,v in enumerate(a):
                if not v:continue
                ii.append(edges);jj.append(3*i+k);vv.append(v/np.sqrt(2))
                if j<N:ii.append(edges);jj.append(3*j+k);vv.append(-v/np.sqrt(2))
            edges+=1
    B=coo_matrix((vv,(ii,jj)),shape=(edges,3*N)).tocsr()
    K=(kap*(B.T@B)).tocsr()
    return K,N,edges
def run(R,kind,launch,method,level):
    K,N,edges=system(R,kind)
    D=3*N;mass=m+load
    y0=np.zeros(14+2*D);y0[7:14]=speed
    if launch=='opposite':y0[11:14]*=-1
    if method=='shift' and kind!='locked':
        y0[14+D:14+D+21]=(b/mass*y0[7:14,None]*axis).ravel()
    def rhs(t,y):
        q=y[:7];v=y[7:14];x=y[14:14+D];w=y[14+D:]
        sign=np.tanh(v/.05);st=np.sin(q);hc=b*np.cos(q)
        tau=9.81*b*s*s*st-2.4e-6*v+2.255e-5*sign*(np.tanh(20*q*sign+3.84)-np.tanh(20*q*sign-5.46))
        if kind=='locked':return np.concatenate((v,tau/J,w,w*0))
        if method=='shift':
            x=x.copy();x[:21]-=(b/mass*st[:,None]*axis).ravel()
        force=-(K@x);f=force[:21].reshape(7,3)@axis
        if method=='direct':
            ac=(f+b*st*v*v-hc*tau/J)/(mass-hc*hc/J)
            aq=(tau-hc*ac)/J
            acc=force/m;acc[:21]+=((ac-f/m)[:,None]*axis).ravel()
        else:
            aq=(tau-hc*(f+b*st*v*v)/mass)/(J-hc*hc/mass)
            acc=force/m;acc[:21]+=((f/mass-f/m)[:,None]*axis).ravel()
        return np.concatenate((v,aq,w,acc))
    def event(i):
        def fun(t,y):return y[i]
        fun.direction=1 if y0[7+i]>0 else -1
        return fun
    dt=[.001,.0005,.00025][level]
    sol=solve_ivp(rhs,(0,.615),y0,method='DOP853',max_step=dt,atol=1e-13/10**level,rtol=1e-10/10**level,events=[event(i) for i in range(7)])
    assert sol.success and all(len(z)==2 for z in sol.t_events)
    return N,edges,np.array([z[1] for z in sol.t_events])
def main():
    rows=[];summary=[]
    for R in range(1,4):
        for launch in ['together','opposite']:
            for method,level in [('direct',0),('direct',1),('shift',2)]:
                times={}
                for kind in (['locked'] if R==1 else [])+['flat','fixed','live']:
                    N,edges,T=run(R,kind,launch,method,level); times[kind]=T
                    if kind=='locked': assert abs(T[3]-.5661983847500274)<1e-8
                    rows.append([R,launch,method,level,kind,N,edges,*T])
                diff=1e6*(times['live']-times['flat'])
                back=1e6*(times['live']-times['fixed'])
                summary.append([R,launch,method,level,diff[3],back[3],np.linalg.norm(diff)/np.sqrt(7),np.linalg.norm(back)/np.sqrt(7)])
                print(*summary[-1],flush=True)
    for name,head,vals in [('ticks','R launch method level support sites bonds A1 A2 A3 center B1 B2 B3',rows),('shifts','R launch method level center_live_flat_us center_live_fixed_us rms_live_flat_us rms_live_fixed_us',summary)]:
        with (out/('m1_'+name+'.csv')).open('w') as f:
            w=csv.writer(f,lineterminator='\n');w.writerow(head.split());w.writerows(vals)
if __name__=='__main__':main()
