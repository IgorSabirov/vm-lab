"""Joint and BBN distances for MH vs VQMH. Run from base as python -B ../fit.py."""
import os,sys,math,csv,json
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
sys.path.insert(0,os.getcwd())
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
from scipy.optimize import minimize_scalar,least_squares
from scipy.linalg import block_diag
import numpy as np
from coupling import e,full,compute
OUT=Path('../results')
OUT.mkdir(exist_ok=True)
def dump(name,rows):
    with (OUT/('fit'+name+'.csv')).open('w',newline='') as f:
        c=csv.DictWriter(f,fieldnames=tuple(rows[0]))
        c.writeheader();c.writerows(rows)
def outjson(name,obj):
    (OUT/('fit'+name+'.json')).write_text(json.dumps(obj,indent=2,allow_nan=False,default=lambda x:x.tolist())+'\n')
meta=json.load(open('obs/summary.json'))
cmb=meta['Planck_BAO']
am,sd=np.array([meta['LBT2026']['D'],meta['LBT2026']['Y'],meta['Li_star_PDG']]).T
obs=np.r_[am,cmb['mean']]
Cov=block_diag(np.diag(sd**2),cmb['cov'])
orig=e.read('out/rates.csv')
times=(800,1600,3200)
p0=.02230
sig=.00018
def w_of(x):return float(.02237+sig*x)
def x_of(w):return (w-.02237)/sig
def model(y,w):return np.r_[y[:3],w,y[3],y[1]]
class Limit:
    def __init__(self,V):
        self.V=V
        self.Vinv=np.linalg.inv(V)
        self.idx=np.array([j for j in range(len(V)) if j!=2])
        block=V[np.ix_(self.idx,self.idx)]
        self.C=np.linalg.cholesky(block)
        self.beta=np.linalg.solve(block,V[self.idx,2])
        self.sigma=np.sqrt(V[2,2]-self.beta@V[self.idx,2])
    def calc(self,r):
        b=r[self.idx]
        z=np.linalg.solve(self.C,b)
        li=(r[2]-self.beta@b)/self.sigma
        return np.r_[z,min(li,0.)],li
    def test(self):
        rows=[]
        b=np.arange(1,len(self.idx)+1)*.25
        r=np.zeros(len(self.V))
        r[self.idx]=self.C@b
        for offset in [-2.,0.,2.]:
            r[2]=self.beta@r[self.idx]+offset*self.sigma
            z,li=self.calc(r)
            def obj(x):
                d=r.copy();d[2]-=x
                return d@self.Vinv@d
            m=minimize_scalar(obj,method='bounded',bounds=(0.,10*self.sigma),options={'xatol':1e-14})
            exact=b@b+min(offset,0.)**2
            assert abs(li-offset)<2e-14 and abs(z@z-exact)<1e-12 and abs(min(obj(0.),m.fun)-exact)<1e-10
            rows.append(dict(h_sigma=li,chi2=z@z,min_direct=min(obj(0.),m.fun),penalty=min(0.,li)**2))
        return rows
def construct(tab):
    A={(r['id'],float(r['shift'])):np.array([float(r[k]) for k in ('D','Y','Li')]) for r in orig if r['table']==tab}
    J=np.array([(A[k,.25]-A[k,-.25])/.5 for k in e.ids]).T
    R=np.eye(12)
    i,j=[e.ids.index(n)for n in ['ddHe3n','ddtp']]
    R[i,j]=R[j,i]=.98
    T=np.eye(6,3);T[5,1]=1
    U=T@J@R@J.T@T.T
    V=Cov+U
    return Limit(V),Limit(V[:3,:3]),dict(data=obs,obs=Cov,model=U,total=V,jacobian=J,rates=e.ids,rate_correlation=R)
D={t:construct(t)for t in 'LR'}
@lru_cache(None)
def state(t,w,s,m,q,f,x):
    a=w_of(x)
    y=e.solve('0',w=a,q=q,table=t)[:4] if f==0. else compute(w,s,m,q=q,F=f,w=a,table=t)[0][:4]
    h=model(y,a)
    z,li=D[t][0].calc(h-obs)
    return h,z,li,float(z@z)
@lru_cache(None)
def background(t,q):
    return one(t,'A',1,12,q,0.)
def one(t,w,s,m,q,f):
    def score(x):return state(t,w,s,m,q,f,float(x))[3]
    r=minimize_scalar(score,bounds=(-6,6),method='bounded',options={'xatol':2e-6 if q>=800 else 1e-5})
    assert r.success and abs(r.x)<5.95
    return float(r.x),float(r.fun)
def calc_pair(job):
    t,w,s=job
    joint,bbn,_=D[t]
    orig_obs={int(r['mask']):r for r in e.read('out/observed.csv')if r['table']==t and r['word']==w and int(r['sign'])==s}
    orig_prof={int(r['mask']):r for r in e.read('out/profiles.csv')if r['table']==t and r['word']==w and int(r['sign'])==s}
    prior=dict(table=t,word=w,sign=s)
    trials=[];pairs=[];slopes=[];profiles=[];tests=[]
    for q in times:
        x0,b0=background(t,q)
        fit={m:one(t,w,s,m,q,1.)for m in (12,15)}
        for m in [12,15]:
            key=dict(**prior,mask=m,q=q)
            si=state(t,w,s,m,q,1.,x_of(p0))
            s0=state(t,w,s,m,q,0.,x0)
            vals0=compute(w,s,m,q=q,F=0.,w=w_of(x0),table=t)[0][:4]
            err0=max(abs(np.log(vals0/s0[0][[0,1,2,4]])))*1e6
            der=(state(t,w,s,m,q,.001,x0)[3]-b0)/.001
            assert der>0
            tests.append(dict(**key,delta_fixed_from_old=si[3]-float(orig_obs[m]['chi98']),delta_free_from_old=b0-float(orig_prof[m]['chi3200']),zero_mesh_ppm=err0,derivative_F_right=der))
            if q==3200:
                assert abs(tests[-1]['delta_fixed_from_old'])<1e-5
                assert abs(tests[-1]['delta_free_from_old'])<1e-5
                for delta in [.001,.0005]:
                    vals=[state(t,w,s,m,q,1.,x_of(p0*math.exp(u)))[0][:3]for u in [-delta,delta]]
                    deriv=np.log(vals[1]/vals[0])/(2*delta)
                    slopes.append(dict(**key,dlogomega=delta,dlnD_dlnomega=deriv[0],dlnY_dlnomega=deriv[1],dlnLi_dlnomega=deriv[2]))
        for mode in ['fixed','omega','asymmetric','both']:
            rec=dict(**prior,q=q,mode=mode)
            states=[];scores=[];bbs=[]
            for name,m in [('MH',12),('VQMH',15)]:
                if mode=='fixed':x,f,dof=x_of(p0),1.,5
                elif mode=='omega' or (mode=='asymmetric'and m==12):x,f,dof=fit[m][0],1.,4
                else:x,f,dof=x0,0.,3
                h,z,li,chi=state(t,w,s,m,q,f,x)
                zb,lib=bbn.calc(h[:3]-obs[:3])
                assert li>0 and lib>0
                rec.update({name+'_'+key:val for key,val in zip(('w','F','chi2','dof_nom','dof_face','li_surplus_sigma','D5','Yp','Li10','Neff'),[h[3],f,chi,dof,4 if f==0 else dof,li,*h[:3],h[4]])})
                states.append(h);scores.append(z);bbs.append(zb)
            v=states[1]-states[0]
            d3=math.sqrt(v[:3]@bbn.Vinv@v[:3])
            d=np.linalg.norm(scores[1]-scores[0])
            d_bbn=np.linalg.norm(bbs[1]-bbs[0])
            d2=v[joint.idx]@np.linalg.solve(joint.V[np.ix_(joint.idx,joint.idx)],v[joint.idx])
            assert abs(d*d-d2)<1e-10
            rec.update(d_joint=d,d_BBN=d_bbn,d_BBN3_symmetric=d3,delta_chi2=rec['MH_chi2']-rec['VQMH_chi2'])
            rec.update(dict(zip(['ppm_D','ppm_Y','ppm_Li','ppm_w'],1e6*np.log(states[1][:4]/states[0][:4]))))
            if mode=='fixed' and q==3200:assert abs(d-float(orig_obs[15]['sigma_vs_MH']))<1e-6
            if mode=='both':assert d==d3==d_bbn==0. and rec['delta_chi2']==0.
            pairs.append(rec)
    for m in (12,15):
        q=400
        key=dict(**prior,mask=m,q=q)
        x0,b0=background(t,q)
        for f in (0.,.001,.01,.05,.125,.25,.5,1.,1.5,2.):
            x,c=one(t,w,s,m,q,f) if f else (x0,b0)
            profiles.append(dict(**key,F=f,omega=w_of(x),chi2=c,delta_from_zero=c-b0))
            assert f==0 or c>b0
        def fun(a):return state(t,w,s,m,q,float(a[1]),float(a[0]))[1]
        def jac(a):
            cols=[]
            for i,h in enumerate((.003,.0005)):
                v=np.eye(2)[i]*h
                cols.append((fun(a+v)-fun(a-v))/(2*h)if i==0 or a[i]>h else(fun(a+v)-fun(a))/h)
            return np.stack(cols,axis=1)
        for a in ([-2.,.15],[2.,1.5]):
            fit2=least_squares(fun,a,jac=jac,bounds=([-6.,0.],[6.,2.]),ftol=1e-10,xtol=1e-8,gtol=1e-7,max_nfev=35)
            rows=dict(**key,start_w=w_of(a[0]),start_F=a[1],omega=w_of(fit2.x[0]),F=fit2.x[1],chi2=fit2.fun@fit2.fun,delta_from_zero=fit2.fun@fit2.fun-b0,nfev=fit2.nfev)
            trials.append(rows)
            assert fit2.success and fit2.x[1]<1e-5 and abs(rows['delta_from_zero'])<5e-5, rows
    return pairs,trials,slopes,profiles,tests
def main():
    assert __debug__
    outjson('_covariance',dict(labels=['D5','Yp','Li10','omega','Neff','Yp_CMB'],**{t:D[t][2]for t in 'LR'}))
    outjson('_lithium',{t:{k:D[t][i].test() for i,k in enumerate(('joint','BBN'))}for t in 'LR'})
    full()
    jobs=list(product('LR','AB',(1,-1)))
    buffer=[[]for _ in range(5)]
    with ProcessPoolExecutor(int(os.environ.get('FIT_JOBS','3')))as pool:
        for ans in pool.map(calc_pair,jobs):
            for buf,arr in zip(buffer,ans):buf.extend(arr)
            print([(r['table'],r['word'],r['sign'],r['mode'],r['d_joint'],r['delta_chi2'])for r in ans[0][-4:]],flush=True)
            for n,rows in zip(['_pairs','_starts','_slopes','_profile','_checks'],buffer):dump(n,rows)
if __name__=='__main__':main()
