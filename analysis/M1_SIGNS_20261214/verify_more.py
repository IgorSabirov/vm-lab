"""Additional checks of the frozen claims, unrounded overlaps and local optimal decision rules."""
from reduce import *
from analytic import delta
def read(name):
    return pd.read_csv(out/(name+'.csv'),float_precision="round_trip",dtype={'sites':str})
a=read("all_subsets");z=read("uniform_subsets")
assert len(a)==16384 and len(z)==49664
tests=[]
def test(name,x,rule,limit):
    ops={"<":np.less,">":np.greater,"=":np.equal}
    passed=bool(ops[rule](x,limit))
    tests.append(dict(test=name,value=x,relation=rule,limit=limit,passed=passed))
    assert passed,name
for label,d in [('base',a),('uniform',z)]:
    assert (d.groupby(['pair','board','t']).size()==128).all()
    test(label+' odd product',d.loc[d.m%2==1,'absD'].max(),'=',0.)
    test(label+' one TV',d.loc[d.m==1,'TV'].max(),'=',0.)
    test(label+' off TV below six',d.loc[(d.m<6)&~d.board,'TV'].max(),'=',0.)
    test(label+' off nonzero product outside support',d.loc[(~d.board)&(d.sites!=d.pair.map(dict(zip(pairs,['123456','123567'])))),'absD'].max(),'=',0.)
z["t"]=z.t.astype(float)
ov=a.merge(z,on=['pair','board','t','mask'])
assert len(ov)==5*512
for name in ['D','TV']:
    test('overlap '+name,max(abs(ov[name+'_x']-ov[name+'_y'])),'<',2e-12)
test('archived high four',a.loc[a.board&(a.stage=='archive')&(a.m==4),'absD'].max(),'>',.05)
test('independent integration',read('recurrence_check').err.max(),'<',1e-11)
test('signed code correction',read('comparison').err.max(),'<',1e-11)
for j,p in enumerate(pairs):
    tem=a[(a.pair==p)&a.primary]
    t=tem[tem.board];f=tem[~tem.board];R=mask_of(us[j])
    test(p+' free D',abs(f.absD.max()-2*(2/np.pi)**3),'<',1.e-14)
    test(p+' free TV at 6 and 7',abs(f.loc[f['mask'].isin([R,127]),'TV']-(2/np.pi)**3).max(),'<',1e-14)
    test(p+' on two',t.loc[t.m==2,'absD'].max(),'>',1e-10)
    test(p+' on 2,4',t.loc[t.m.isin([2,4]),'absD'].max(),'<',.05)
    test(p+' on below six TV',t.loc[t.m<6,'TV'].max(),'<',t.loc[t['mask']==R,'TV'].iat[0])
    for tag,low in ([('25',.0005),('2456',.04)] if j==0 else [('26',.01),('2567',.03)]):
        for ti in [358,362]:
            val=a[a.board&(a.t==ti)&(a.pair==p)&(a.sites==tag)].absD.iat[0]
            test(p+' '+tag+' at '+str(ti),val,'>',low)
# At the two candidate times compare two independently ordered channel approximations.
g=np.load('input/local.npz');loc=[];detail=[];rows=[]
sgn=1-2*bits
f0=sgn[:,6]*np.sign(sgn[:,:3].sum(1))
assert np.array_equal(W@f0/128,.5*((masks==65).astype(int)+(masks==66)+(masks==68)-(masks==71)))
for key in sorted((k for k in g.files if 'K' not in k),key=float):
    t=float(key);center=645 if t<655 else 665
    C,R,_=matrices(g,key)
    D,_=delta(C,R,32)
    H=gauss(C,R,6)
    gherr=abs(H[:,:,1]-D).max()
    assert gherr<1e-11
    for j,p in enumerate(pairs):
        for board,sig in [(True,D[j]),(False,off(t)[j,:,1])]:
            d=describe(sig,p,key,j,board)
            for h,v in enumerate(d):
                v['stage']='local'
                mu=H[j,h,0] if board else int(h==0)
                v['N5']=25*(2-2*mu**2-.5*sig[h]**2)/sig[h]**2 if abs(sig[h])>1e-150 else np.inf
            rows+=d
    if t==center:
        x=z[z.board&(z.t==t)].sort_values(['pair','mask']).D.to_numpy().reshape(2,128)
        test('refined channel '+key,abs(D-x).max(),'<',1e-10)
    v=D[1];full=W@v/128
    rule=f0*(1 if center==645 else -1)
    tv=tvs(v);TVall=tv[-1];TVrule=full@rule/2
    diff=np.count_nonzero(rule!=np.sign(full))
    if abs(t-center)<.015:test('majority '+key,diff,'=',0)
    item=dict(t=t,center=center,TV7=TVall,TV1237=tv[71],TV_fixed=TVrule,TVbest3=tv[sizes==3].max(),
              different_outcomes=diff,min_signed_margin=(rule*full).min(),GHerror=gherr,
              D_fixed=2*TVrule,best_success=.5*(1+TVall),success_fixed=.5*(1+TVrule))
    loc.append(item)
    P=W@np.column_stack([H[1,:,0]+v/2,H[1,:,0]-v/2])/128
    assert P.min()>0 and abs(P.sum(axis=0)-1).max()<1e-13
    for i,b in enumerate(bits):
        detail.append(dict(t=t,outcome=''.join('-' if x else '+' for x in b),Pplus=P[i,0],Pminus=P[i,1],difference=full[i],
                           decision=rule[i],optimal_decision=np.sign(full[i])))
save(tests,'hypotheses');save(loc,'majority');save(detail,'decisions')
df=pd.DataFrame(rows)
save(df,'local_subsets');save(best(df),'local_winners')
print(pd.DataFrame(loc)[['t','TV7','TV1237','TV_fixed','different_outcomes','min_signed_margin']].to_string(index=False))
print('tests',len(tests))

