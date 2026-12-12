import numpy as np,pandas as pd
from pathlib import Path
import sys,subprocess,time,json
from scipy.optimize import brentq
p=Path(sys.argv[1]).resolve(); src=Path(__file__).resolve().parent
out=Path(sys.argv[2]);out.mkdir()
tag="ACIZ"
keys='D bit new_threshold target_rad v6 period v7 alpha7_rad Wesc_J Wfield_J heat_J residual_J'.split()
rows=[]; contr=[];roots=[];audit=[]
t=time.monotonic()
for n in [1024,2048,4096,8192]:
    P=subprocess.Popen([str(p/'plant'),str(p/str(n))],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
    def one(history,memory,a,mode="on",clamp=1,coupling=1,refine=1,tau=.005):
        request=f'{mode} {tag.index(history)} {tag.index(memory)} {clamp} {a:.16g} {tau} {coupling} {refine} 0'
        P.stdin.write(request+'\n');P.stdin.flush()
        x=[float(y) for y in P.stdout.readline().split()]
        assert len(x)==len(keys)
        return dict(zip(keys,x))
    def factorial(name,a=.25,mode="on",clamp=1,coupling=1,refine=1,tau=.005,states='AC',memories='AC',save=True):
        x=[]
        for f in states:
            for m in memories:
                y=one(f,m,a,mode,clamp,coupling,refine,tau)
                x.append(y['period'])
                if save:rows.append(dict(N=n,test=name,a_mrad=a,tau_s=tau,mode=mode,field=f,memory=m,speed_match=clamp,field_on=coupling,refine=refine,**y))
        aa,ac,ca,cc=np.array(x)
        M=((ac-aa)+(cc-ca))/2;F=((ca-aa)+(cc-ac))/2
        meta=dict(N=n,test=name,a_mrad=a,tau_s=tau,**dict(zip(['AA','AC','CA','CC'],x)))
        meta.update(memory_ns=M*1e9,field_ns=F*1e9,native_ns=(cc-aa)*1e9,swap_ns=(ca-ac)*1e9,interaction_ns=((cc-ca)-(ac-aa))*1e9)
        if save:contr.append(meta)
        return meta
    main=factorial('on')
    for a in [0,.01,.025,.05,.1,.25,.5,1.]:factorial('scan',a)
    for tau in [.001,.002,.01,.025,.05,.1,.25,.5,1.]: factorial('relax',tau=tau)
    base=factorial('off',mode='off')
    wk=factorial('weak',mode='weak')
    reverse=factorial('inverse',a=-.25)
    tight=factorial('refined',refine=2)
    short=factorial('without_field',coupling=0)
    late=factorial('late_remove',states='AZ')
    unc=factorial('no_clamp',clamp=0)
    old=factorial('old',mode='off',clamp=0)
    same=factorial('same_launch',states='AI',memories='AI',clamp=0)
    common=factorial('same_launch_clamped',states='AI',memories='AI',clamp=1)
    same0=factorial('same_launch_off',mode='off',states='AI',memories='AI',clamp=0)
    field_only=factorial('common_packet_donors',states='AI',memories='AC',clamp=1)
    f=lambda g:factorial('root',a=g,save=False)['swap_ns']
    rt=brentq(f,0,.25,xtol=2.e-11)
    met=factorial('root',a=rt)
    roots.append([n,rt,met['swap_ns'],f(rt-1e-5),f(rt+1e-5)])
    for c in [main,base,wk,reverse,unc,tight,short,late,same,common,field_only,met]:
        assert abs(c['native_ns']-(c['field_ns']+c['memory_ns']))<1e-5
        assert abs(c['swap_ns']-(c['field_ns']-c['memory_ns']))<1e-5
    for k in ['AA','AC','CA','CC']:
        assert main[k]==late[k]
        assert base[k]==wk[k]
    assert abs(short['field_ns'])<.01 and abs(same['memory_ns'])<.01 and abs(common['memory_ns'])<.01
    ref=pd.read_csv(src/'base/expected.csv',float_precision='round_trip')
    for label,key0,key1 in [('fixed',old,'AC'),('same_launch',same0,'AC')]:
        for k,c in enumerate(key1):
            v=ref[(ref.N==n)&(ref['case']==c)&(ref['match']==label)].iloc[0].P7
            delta=(key0[c+c]-v)*1e9
            audit.append([n,label,c,v,key0[c+c],delta])
            if n>=4096:assert abs(delta)<.1
    print(n,main['memory_ns'],main['field_ns'],main['swap_ns'],rt,'mrad')
    P.stdin.close();assert P.wait()==0
outf=lambda frames,file:frames.to_csv(out/file,index=False,float_format='%.17g')
outf(pd.DataFrame(rows),'measurements.csv')
outf(pd.DataFrame(contr),'contrasts.csv')
outf(pd.DataFrame(roots,columns=['N','a_mrad','root_ns','minus_10nrad_ns','plus_10nrad_ns']),'roots.csv')
outf(pd.DataFrame(audit,columns=['N','condition','row','reference','recalc','difference_ns']),'baseline.csv')
print('seconds',time.monotonic()-t)
