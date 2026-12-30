"""Connect each variant to the fixed R131 readout. Average before the BBN solve."""
import sys,os,csv,json
sys.path.insert(0,os.getcwd())
from itertools import product
from fractions import Fraction as R
from pathlib import Path
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import numpy as np
import coupling as c
import engine as e
import fit
from prep import write,OUT
ref=c.full()
def load(n):return e.read(OUT/(n+'.csv'))
cp={(r['word'],int(r['cut']),int(r['sign']),r['law'],int(r['j'])):r for r in load('prep24')}
ec={(r['word'],int(r['cut']),int(r['sign']),int(r['j']),int(r['k'])):r for r in load('echo_split')}
def contrast():
    yield 'C_real_phase','real_minus','real_plus'
    yield 'C_real_dephase','real_minus','real_deph'
    yield 'C_real_conj','real_minus','real_conj'
    yield 'C_i_phase','i_minus','i_plus'
    yield 'C_i_dephase','i_minus','i_deph'
    yield 'C_i_conj','i_minus','i_conj'
    yield 'C_i_conj_rezero','i_self','i_conj_self'
    yield 'C_i_mixture','i_minus','i_mix'
    yield 'A_i_Q_minus_VQ','i_Q','i_minus'
    yield 'A_real_Q_minus_VQ','real_Q','real_minus'
    for j in ['echo','same','22','44','sym']:
        for cmp,x,y in [('all','ab','q'),('phase_S','ph','q'),('phase_C','ab','env'),('env_Q','env','q')]:
            yield j+'_'+cmp,j+'_'+x,j+'_'+y
def profiles(w,i,s):
    def r(l,j,col='pi2'):return R(cp[w,i,s,l,j][col])
    def b(l,j,idx=0):return ref[w,i,s,l,j][idx]
    def fold(nm,seq,rzero=False):
        xs=[]
        for j,f,p in seq:
            z=r('S',j) if rzero else b('S',j)
            if rzero:assert z==r('S',j,'minus_pi2')
            else:assert z in (0,1)
            xs.append((f,p,abs(p-z)))
        assert sum(a for a,_,_ in xs)==1
        return xs
    ans={}
    for name,l,col in [('minus','minus',0),('conj','minus',0),('deph','minus',1),('plus','plus',0),('Q','solo',0)]:
        ans['real_'+name]=fold(name,[(j,R(1,8),b(l,j,col))for j in range(1,9)])
    for name,l,col in [('minus','minus','pi2'),('plus','plus','pi2'),('conj','minus','minus_pi2'),('mix','minus','mixture'),('deph','minus','dephased_pi2'),('Q','solo','pi2'),('self','minus','pi2'),('conj_self','minus','minus_pi2')]:
        ans['i_'+name]=fold(name,[(j,R(1,8),r(l,j,col))for j in range(1,9)],name.endswith('self'))
    for run in ['echo','same','22','44','sym']:
        pairs=[(j,n-j,R(1,7*(n-1)))for n in range(2,9) for j in range(1,n)]
        if run in ('22','44'): pairs=[(int(run[0]),int(run[1]),R(1))]
        if run=='sym':pairs=[(j,j,R(1,4))for j in range(1,5)]
        for name,col in [('q','p_q'),('ab','p_echo'),('ph','p_phase'),('env','p_env')]:
            if run=='same'and name!='q':col+='_qread'
            ans[run+'_'+name]=fold(name,[(j+k,f,R(ec[w,i,s,j,k][col]))for j,k,f in pairs])
    return ans
def split(w,s):
    bycut=[profiles(w,i,s)for i in range(24)]
    ages=sorted({t for i in range(24)for h in range(8)if (t:=c.markers[c.motif(w,i),h])is not None})
    hist={};aux={};pr=[]
    for key in bycut[0]:
        tmap=defaultdict(R);dx=[]
        for i in range(24):
            a=bycut[i][key]
            x=sum(f*y for f,_,y in a)
            n=c.E[w,s,i];v=c.E[w,s,(i+s)%24]
            yy=n+x*(v-n)
            assert 0<=x<=1 and yy>0
            dx.append(x)
            for h in range(8):
                t=c.markers[c.motif(w,i),h]
                if t is not None:tmap[t]+=yy
            pr.append([w,s,key,i,x,n,v,yy])
        hist[key]=tuple(tmap[t]for t in ages)
        aux[key]=dx
    for ky,mode,m in [('real_minus','main',15),('real_plus','plus',15),('real_deph','dephase',15),('real_Q','main',14)]:
        t,v,q=c.series(w,s,m,mode)
        assert sum(hist[ky])==q and np.array_equal(t,np.array(ages)) and np.array_equal(v,np.array([float(z/4608)for z in hist[ky]]))
    zh=[]
    for cmp,a,b in contrast():
        d=[x-y for x,y in zip(hist[a],hist[b])]
        n=np0=nc=0
        for i in range(24):
            n+=len(bycut[i][a])
            np0+=sum(r[1]!=z[1]for r,z in zip(bycut[i][a],bycut[i][b]))
            nc+=int(aux[a][i]!=aux[b][i])
        zh.append([w,s,cmp,a,b,n,np0,nc,sum(z!=0 for z in d),sum(d),float(sum(d)),float(sum(map(abs,d)))])
    return hist,ages,pr,zh
def worker(job):
    w,s,hist,ages,q=job
    runs=[];delta=[];T=np.array(ages)
    for tab in 'LR':
        @lru_cache(None)
        def solve(seq):
            v=np.array([float(b/4608)for b in seq])
            y=e.solve(w,w=.02230,F=1.,lam=1.,q=q,table=tab,law=(T,v),birth=c.begin,details=True)[0]
            assert y[4]<1e-8 and y[9]<1e-10
            score,li=fit.D[tab][0].calc(fit.model(y,.02230)-fit.obs)
            assert li>0
            return y,score
        for name,v in hist.items():
            y,z=solve(v)
            runs.append([w,s,tab,q,name,*y[:4],y[6],y[5],float(sum(v)),z@z])
        for name,a,b in contrast():
            y1,z1=solve(hist[a]);y0,z0=solve(hist[b])
            dv=1e6*np.log(y1[:3]/y0[:3])
            delta.append([w,s,tab,q,name,*dv,np.linalg.norm(z1-z0),z0@z0-z1@z1])
        for j in ['echo','same','22','44','sym']:
            y1,z1=solve(hist[j+'_ab']);y2,z2=solve(hist[j+'_env'])
            y3,z3=solve(hist[j+'_ph']);y4,z4=solve(hist[j+'_q'])
            val=1e6*(np.log(y1[:3]/y2[:3])-np.log(y3[:3]/y4[:3]))
            delta.append([w,s,tab,q,j+'_interaction',*val,np.linalg.norm((z1-z2)-(z3-z4)),''])
    return runs,delta
def main():
    jobs=[];cuts=[];kz=[]
    for w,s in product('AB',[1,-1]):
        hist,ages,pr,zh=split(w,s)
        cuts+=pr;kz+=zh
        for q in [800,1600,3200]:
            jobs.append((w,s,hist,ages,q))
    write('bridge_stage','word sign case left right trials changed_trials changed_cuts changed_times delta_units_exact delta_units L1_units',kz)
    write('bridge_cuts','word sign case cut mean_shift E E_neighbor E_read',cuts)
    runs=[];d=[]
    with ProcessPoolExecutor(int(os.environ.get('BBN_WORKERS','4')))as pool:
        for a,b in pool.map(worker,jobs):
            runs+=a;d+=b
    write('bridge_runs','word sign table q case D5 Yp Li10 Neff Tmin_keV Tmax_keV units chi2',runs)
    write('bridge_delta','word sign table q case D Y Li d_joint dchi2',d)
    v={(w,s,t,q,k):np.array(row[:3])for w,s,t,q,k,*row in d}
    out=[]
    for w,s,t,q,k in v:
        if q!=3200:continue
        def val(h):return v[w,s,t,h,k]
        out.append([w,s,t,k,*val(q),*abs(val(3200)-val(1600)),*abs(val(1600)-val(800))])
    write('bridge_precision','word sign table case D Y Li hi_med_D hi_med_Y hi_med_Li med_lo_D med_lo_Y med_lo_Li',out)
    print('Max changes, high vs medium and medium vs low (ppm)',np.max([a[7:]for a in out],axis=0))
if __name__=='__main__':main()
