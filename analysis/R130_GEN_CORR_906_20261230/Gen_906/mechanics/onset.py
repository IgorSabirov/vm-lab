import os,sys,csv,zipfile,tempfile
from pathlib import Path
import numpy as np
os.chdir(Path(__file__).resolve().parent)
with tempfile.TemporaryDirectory() as tmp:
    with zipfile.ZipFile('input/metronomes_moving_base.zip') as z:
        z.extractall(tmp)
    sys.path.insert(0,tmp)
    import experiment as e
    p=e.parameters(.5)
    c,_,mu,g,_,l1,l2,_=p
    lengths=np.array([l1,l2])
    def jac(u):
        v=u[0];q=u[1:3];w=u[3:5]
        force=-q/lengths+g*w
        acc=(-c*v-mu*lengths@force)/(1-2*mu)
        return np.r_[acc,w,force-acc/lengths]
    J=np.asarray([jac(q) for q in np.eye(5)]).T
    ev,X=np.linalg.eig(J)
    with open('jacobian.csv','w') as f:
        w=csv.writer(f); w.writerow(['Re','Im','lag_q1_over_q2','amplitude_ratio_q1_over_q2'])
        for j,z in enumerate(ev):
            ratio=X[1,j]/X[2,j]
            w.writerow([z.real,z.imag,np.angle(ratio),abs(ratio)])
    with open('onset.csv','w') as f:
        w=csv.writer(f);w.writerow(['step','trigger','id','branch','omega','omega1','omega2','lag','Rlag','mean_mag','min_mag','energy'])
        for h in [.05,.025]:
            for case in ['rest','small','one_block']:
                from collections import Counter
                classes=Counter()
                for i,y in enumerate(e.initials):
                    if case=='rest' and i>0:break
                    y0=y*1e-8 if case=='small' else np.zeros(6)
                    if case=='one_block':y0=e.run(y0,p,.25,.012,812700+i,step=h)[-1]
                    out=e.run(y0,p,2400,step=h)
                    if case=='rest':
                        assert np.all(out==0)
                        stats=['']*7;branch='rest'
                    else:
                        stats=e.stats(out[-1600:]);branch=e.branch(stats)
                    w.writerow([h,case,i,branch,*stats,e.energy(out[-1],p)])
                    classes[branch]+=1
                f.flush();print(h,case,classes,flush=True)
