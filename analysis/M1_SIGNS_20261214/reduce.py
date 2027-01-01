"""Complete observed-data comparison. Use a bit mask, with bit 0 for site 1; code 0 for a plus sign."""
from core import *
from analytic import pair_exact
from scipy.special import roots_hermitenorm,eval_hermitenorm
from scipy.stats import norm
rec=np.load(out/'recurrence.npz')
G=np.load(out/'gh.npz')
@lru_cache(None)
def sub(h):
    idx=masks[(masks&h)==masks];return idx,W[np.ix_(idx,idx)]
def tvs(D):
    tv=np.zeros(128)
    for h in masks:
        i,w=sub(h)
        tv[h]=.5*np.mean(abs(w@D[i]))
    return tv
def describe(x,name,k,j,b,T=0.):
    tv=tvs(x)
    rows=[]
    for h in masks:
        row=dict(pair=name,t=float(k),stage='archive' if k in times else 'extra',primary=ismain(k) and isprimary(j,k),board=b,
                 m=sizes[h],mask=h,sites=sites[h],D=x[h],absD=abs(x[h]),TV=tv[h],T=T)
        rows.append(row)
    return rows
def full():
    allrows=[];heat=[];prob=[];flags=[];maps=[]
    for k in allkeys:
        for b in [True,False]:
            for pi,name in enumerate(pairs):
                if b:
                    x=rec[k+'K0.0'][pi]
                    a=G[k+'_8'][pi,:,0]
                    for T in (1.e-9,300.):
                        heat.extend(describe(rec[k+'K'+str(T)][pi],name,k,pi,b,T))
                else:
                    a,x=off(k)[pi].T
                rows=describe(x,name,k,pi,b)
                P=W@np.column_stack([a+x/2,a-x/2])/128
                err_complement=abs(P-P[::-1]).max()
                err_norm=abs(P.sum(0)-1).max()
                assert err_complement<2e-14 and err_norm<2e-13 and P.min()>-1e-14
                for w in masks:
                    prob.append(dict(pair=name,t=k,board=b,outcome=''.join('-' if y else '+' for y in bits[w]),plus=P[w,0],minus=P[w,1]))
                errM=0.;minstep=np.inf
                for h,row in enumerate(rows):
                    i,u=sub(h)
                    # marginalise the 128 outcomes independently
                    L=np.array([np.bincount(masks&h,weights=p0,minlength=128)[i] for p0 in P.T])
                    tv2=abs(L[0]-L[1]).sum()/2
                    errM=max(errM,abs(tv2-row['TV']))
                    if h:
                        minstep=min(minstep,min(row['TV']-rows[h^(1<<int(j))]['TV'] for j in sets[h]))
                    assert row['TV']+2e-14>=.5*row['absD']
                    mu=a[h]
                    n=(2-2*mu*mu-.5*x[h]**2)/x[h]**2 if abs(x[h])>1e-150 else np.inf
                    row.update(mean=mu,mean_plus=mu+x[h]/2,mean_minus=mu-x[h]/2,
                               Pguess=(1+row['TV'])/2,N1=n,N5=n*25)
                    if k in (str(targets[pi]),'360.0') and b and h!=0:
                        post=u@x[i]/len(i)
                        for l,w in enumerate(i):
                            maps.append(dict(pair=name,t=k,sites=sites[h],pattern=''.join('-' if bits[w][j] else '+' for j in sets[h]),
                                             probability_plus=L[0,l],probability_minus=L[1,l],difference=post[l]))
                assert errM<2e-13 and minstep>=-1e-13
                flags.append(dict(t=k,pair=name,board=b,complement=err_complement,normalization=err_norm,minimum=P.min(),minimum_TV_step=minstep,marginal_error=errM))
                allrows+=rows
    save(allrows,'all_subsets');save(prob,'joint7');save(flags,'probability_checks');save(maps,'marginals');save(heat,'thermal')
    return pd.DataFrame(allrows),pd.DataFrame(heat)
def best(df):
    keys=['pair','t','primary','stage','board','T','m'];d=df.groupby(keys)
    y=df.loc[d.absD.idxmax()].copy();y.loc[y.absD==0,'sites']='-'
    z=df.loc[d.TV.idxmax()].copy();z.loc[z.TV==0,'sites']='-'
    z=z[keys+['sites','TV']].rename(columns={'sites':'TVsites'})
    return y[keys+['sites','D','absD']].merge(z,on=keys)
def compare(df):
    ref=pd.read_csv('results/user_tstar.csv',dtype={'sites':str})
    r=[]
    for row in ref.itertuples():
        q=df[(df.primary)&(df.pair==row.pair)&(df.sites==row.sites)]
        for b,val in [(True,row.contrast_board),(False,row.contrast_free)]:
            f=q[q.board==b].D.iloc[0]
            a=(val if row.m!=4 else -val)
            r.append(dict(pair=row.pair,m=row.m,sites=row.sites,board=b,user=val,ours=f,raw_err=abs(val-f),
                          direction_changed=bool(f*val<0),corrected=a,err=abs(a-f)))
    save(r,'comparison');c=pd.DataFrame(r)
    print('max errors after change',c.err.max(),'sign corrections',sum(c.direction_changed))
    assert c.err.max()<1.e-10
def stress():
    checks=[];h=roots_hermitenorm(6)[0][3]
    shift=[]
    for k in allkeys:
        if k in ['360.0','358.0','362.0']:
            samples=[(extra,p+k) for p in ['','run1_','run2_']]
        elif k in map(str,targets):
            samples=[(main,p+k) for p in ['2048_','2450_','3072_']]
        else:samples=[]
        for d,key in samples:
            C,R,_=matrices(d,key)
            val=gauss(C,R,6)[:,:,1]
            for pi,name in enumerate(pairs):
                err=abs(val[pi]-rec[k+'K0.0'][pi])
                checks.append(dict(t=k,base=key,pair=name,max2=max(err[sizes==2]),max4=max(err[sizes==4]),max6=max(err[sizes==6])))
        C,R,sd=at(k)
        for pi,u in enumerate(us):
            for j,c in enumerate(C):
                z=c[u>0].conj().prod()*c[u<0].prod()
                D=-4*norm.pdf(h)*eval_hermitenorm(5,h)*z.imag
                shift.append(dict(pair=pairs[pi],t=k,stage='archive' if k in times else 'extra',site=j+1,threshold_over_sd=h,
                                  threshold_in_x=h*sd[j],D_shift=D,D_absolute=2*D,raw_D=0.))
    save(checks,'grid_check');save(shift,'alternative')
    print('grid',pd.DataFrame(checks)[['max2','max4','max6']].max())
    z=pd.DataFrame(shift);q=z[z.stage=='archive'];print(q.loc[q.D_shift.abs().groupby(q.pair).idxmax()])
if __name__=='__main__':
    x,h=full();compare(x);stress()
    s=best(x);save(s,'winners');heat=best(h);save(heat,'thermal_best')
    print(s[s.board&(s.primary|s.t.isin([360.,358.,362.]))].to_string(index=False))
    q=x[(x.stage=='archive')&(x.board)&(x.absD>0)]
    print('archival peaks')
    print(q.loc[q.groupby(['pair','m']).absD.idxmax()][['pair','m','sites','t','D','TV','N5']].to_string(index=False))
    q=s[s.board&(s.stage=='archive')]
    print('peak TV');print(q.loc[q.groupby(['pair','m']).TV.idxmax()].to_string(index=False))
    for m in [2,4]:
        z=q.pivot(index=['pair','t'],columns='m',values='absD')
        print(m,'stronger than 6',z[z[m]>z[6]].to_string())
    print('rows',len(x),len(h))
