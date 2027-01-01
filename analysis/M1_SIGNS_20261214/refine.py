from reduce import *
def run():
    d=np.load('input/uniform.npz')
    rows=[];checks=[]
    for key in [k for k in d.files if 'K' not in k]:
        C,R,_=matrices(d,key)
        v=gauss(C,R,6);v4=gauss(C,R,4)
        err=max(abs(pair_exact(C[sets[h]],R[tuple(sets[h])],u)-v[j,h,1])
                   for h in np.where(sizes==2)[0] for j,u in enumerate(us))
        assert err<1e-11 and abs(v-v4).max()<1e-9
        checks.append(dict(t=key,err2=err,err46=abs(v-v4).max()))
        for mode,F in [('on',v),('off',off(key))]:
            for j,name in enumerate(pairs):
                a,x=F[j].T
                desc=describe(x,name,key,j,mode=='on')
                for h,item in enumerate(desc):
                    item['stage']='uniform'
                    item['N5']=25*(2-2*a[h]**2-.5*x[h]**2)/x[h]**2 if abs(x[h])>1e-150 else np.inf
                rows+=desc
    q=pd.DataFrame(rows);save(q,'uniform_subsets')
    w=best(q);save(w,'uniform_winners');save(checks,'uniform_check')
    s=q[(q.board)&(q.m.isin([2,4,6]))]
    print('peaks')
    print(s.loc[s.groupby(['pair','m']).absD.idxmax()][['pair','t','sites','m','D','TV','N5']].to_string(index=False))
    z=w[w.board].pivot(index=['pair','t'],columns='m',values='TV')
    v=z.div(z[7],axis=0)
    for p in pairs:
        print(p)
        print(v.loc[p].nlargest(4,2).to_string())
        print('max fractional TV and times')
        print(pd.DataFrame({'max':v.loc[p].max(),'time':v.loc[p].idxmax()}))
    print('worst errors',pd.DataFrame(checks).max())
if __name__=='__main__':run()
