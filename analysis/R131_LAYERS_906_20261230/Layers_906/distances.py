"""Distance in the metric of the observation likelihood, fixed omega, unchanged D+D sensitivity matrix."""
from audit import *
def metric(tab,rho):
    meta=json.load(open('obs/summary.json')); sky=meta['Planck_BAO']
    obs,sd=np.array([meta['LBT2026']['D'],meta['LBT2026']['Y'],meta['Li_star_PDG']]).T
    mu=np.r_[obs,sky['mean']]
    V=np.zeros((6,6));V[:3,:3]=np.diag(sd**2);V[3:,3:]=sky['cov']
    rates=read('out/rates',table=tab)
    J=np.array([2*(vec(one(rates,id=k,shift=.25))-vec(one(rates,id=k,shift=-.25)))for k in e.ids]).T
    basis=np.vstack([J,np.zeros((2,12)),J[1]])
    R=np.eye(12);R[2,3]=R[3,2]=rho
    V+=basis@R@basis.T
    idx=[0,1,3,4,5];W=np.linalg.inv(V[np.ix_(idx,idx)])
    def profile(y):
        r=np.r_[y[:3],.02230,y[3],y[1]]-mu
        b=r[idx]
        surplus=r[2]-V[2,idx]@W@b
        var=V[2,2]-V[2,idx]@W@V[idx,2]
        assert surplus>0
        return b,b@W@b,surplus/np.sqrt(var)
    def calc(u,v):
        a,chi1,s1=profile(u);b,chi0,s0=profile(v)
        h=a-b
        return dict(joint=np.sqrt(h@W@h),BBN=np.sqrt(h[:2]@np.linalg.solve(V[:2,:2],h[:2])),chi2_left=chi1,chi2_right=chi0,delta_chi2=chi0-chi1,min_li_sigma=min(s1,s0))
    return calc
if __name__=='__main__':
    out=[];z=read('window_norm',q=3200)
    for tab,rho in product('LR',[0,.98,1]):
        calc=metric(tab,rho)
        for a in z:
            if a['table']!=tab:continue
            v=calc(np.r_[vec(a,C,'left_'),float(a['Neff'])],np.r_[vec(a,C,'right_'),float(a['target'])])
            if rho==.98 and a['n']=='8' and a['case']=='color' and a['mode']=='raw':
                t=one(read('../results/fit_pairs',q=3200,mode='fixed',table=tab),word=a['word'],sign=a['sign'])
                assert abs(v['joint']-float(t['d_joint']))<1e-11
            out.append({**{k:a[k]for k in ('word','sign','n','case','mode','table')},'rho':rho,**v})
    write('distances',out)
