"""Paired analyses from observations alone. S2OUT points to a separate replay tree."""
import pandas as pd
import numpy as np
import os,sys
from pathlib import Path
from itertools import product
D=Path(os.environ.get("S2OUT",Path(__file__).resolve().parent))/'results'
prefix='partial_' if '--partial' in sys.argv else ''
S=['CS','CM','CL','GS','GM']
keys=['step','setting','root','b']
idkeys=keys+['j']
def get(name,pre=prefix):
    return pd.read_csv(D/(pre+name+'.csv'),keep_default_na=False)
def save(data,name):
    pd.DataFrame(data).to_csv(D/(prefix+name+'.csv'),index=False,float_format='%.12g')
def P(z):
    return z.to_numpy() if hasattr(z,'to_numpy') else np.asarray(z)
def signs(z):
    z=P(z)
    return dict(pos=int((z>0).sum()),tie=int((z==0).sum()),neg=int((z<0).sum()))
def splits(f):
    for (h,s),a in f.groupby(['step','setting']):
        yield dict(step=h,setting=s),a

def summary(c):
    sums='event connected five stableY_event lab_event perp_event lab_any core_event Y plane same opposite full D Ycut startplane'.split()
    means='m sep keep core_keep rms rmscore area area_mean area1024 pairs touched touched_g n_near tilt shift donor_own cut_own free_own free_other free_accuracy free_ok_rel lab_own lab_accuracy near_own near_accuracy far_own far_accuracy'.split()
    report=[];roles=[];roots=[];ctrl=[]
    for head,x in splits(c):
        for name,z in [('03',x[x.aligned]),('12',x[~x.aligned]),('all',x)]:
            row=dict(**head,arms=name,n=len(z),**{k:z[k].sum() for k in sums},
                **{k:z[k].mean() for k in means},**{'E'+str(j):int(z.loc[z.j==j,'event'].sum()) for j in range(4)})
            row.update(D5init=z.D5init.sum(),D5ret=z.D5ret.sum(),
               no_D5=int((z.D5ret==0).sum()),no_D5_success=int(((z.D5ret==0)&(z.event==1)).sum()),
               misses=int((z.event==0).sum()),miss_acc=z.loc[z.event==0,'free_accuracy'].mean(),
               cut0_success=int(((z.Ycut==0)&(z.event==1)).sum()),cut3_lost=int(((z.Ycut>=3)&(z.event==0)).sum()),
               CB0_success=int(((z.startplane==0)&(z.five==1)).sum()),
               joint=int((z.event*z.five).sum()),stable19=int((z.fixed19>=3).sum()),
               area_error=np.max(abs(z.area-z.area1024)),area_error_mean=abs(z.area-z.area1024).mean())
            report.append(row)
        for j,z in x.groupby('j'):
            roles.append(dict(**head,j=j,n=len(z),**{k:z[k].sum() for k in sums},
                 own=z.free_own.mean(),other=z.free_other.mean(),acc=z.free_accuracy.mean(),
                 D5ret=z.D5ret.sum(),D5init=z.D5init.sum()))
        for r,z in x.groupby('root'):
            a=z[z.aligned];u=z[~z.aligned]
            roots.append(dict(**head,root=r,n_each=len(a),a=a.event.sum(),u=u.event.sum(),
               contrast=a.event.mean()-u.event.mean(),dY=a.Y.mean()-u.Y.mean(),
               **{'j'+str(j):int(z.loc[z.j==j,'event'].sum()) for j in range(4)}))
        for v in ['lab_event','core_event','five','connected','stableY_event']:
            ctrl.append(dict(**head,other=v,both=int((x.event*x[v]).sum()),Yonly=int((x.event>x[v]).sum()),
                        otheronly=int((x.event<x[v]).sum()),neither=int(((x.event+x[v])==0).sum())))
    save(report,'summary');save(roles,'arms');save(roots,'roots');save(ctrl,'detectors')

def blocks(c):
    fv=['event','Y','five','core_event','connected','lab_event','stableY_event','area_mean',
        'area','core_keep','keep','donor_own','cut_own','free_own','free_accuracy','D']
    zz=[]
    for a,z in c.groupby(keys):
        z=z.sort_values('j')
        assert z.j.tolist()==list(range(4))
        w=dict(zip(keys,a))
        for q in ['Y','plane','event','D5ret']:
            for j in range(4):w[q+str(j)]=z[q].iloc[j]
        dx=P(z[fv]).T@np.array([.5,-.5,-.5,.5])
        for k,r in zip(fv,dx):w['d_'+k]=r
        for k in ['donor_own','cut_own','free_own','free_other','free_accuracy','near_own','far_own','lab_own','area','area_mean','core_keep','keep','rmscore','D']:
            w[k]=z[k].mean()
        zz.append(w)
    tab=pd.DataFrame(zz)
    save(tab,'blocks')
    return tab

def comparisons(c,t):
    # Shared random indices over all paired measurements, fixed 8 roots.
    gen=np.random.default_rng(3129062)
    draw=gen.integers(0,3,size=(20000,8,3))
    records=[];dis=[]
    def estimate(a,kind,old,new):
        a=a.sort_index()
        assert a.index.names==['root','b']
        for k in a.columns:
            if k not in ['d_event','d_Y','d_five','d_core_event','d_lab_event','d_connected','d_stableY_event',
                        'core_keep','area','area_mean','donor_own','cut_own','free_own','free_other','free_accuracy','far_own','lab_own']:continue
            u=P(a[k]).reshape(8,-1)
            lo=hi=np.nan
            if u.shape[1]==3:
                v=u[np.arange(8)[None,:,None],draw].mean(axis=(1,2))
                lo,hi=np.quantile(v,[.025,.975])
            m=u.mean(axis=1);left=(m.sum()-m)/7
            records.append(dict(kind=kind,old=old,new=new,n=u.size,metric=k,mean=u.mean(),lo=lo,hi=hi,
                       minus_root_min=left.min(),minus_root_max=left.max(),**signs(u),
                       **{'root_'+k:v for k,v in signs(m).items()}))
    def part(data,h,s,isdata=False,small=False):
        a=data[(data.step==h)&(data.setting==s)]
        if small:a=a[a.b==4]
        idx=['root','b']+(['j'] if isdata else [])
        return a.drop(columns=['step','setting']).set_index(idx).sort_index()
    def compare(h,k,s,r,kind):
        small=h!=k
        old=s+str(h);new=r+str(k)
        left=part(t,h,s,small=small);right=part(t,k,r,small=small)
        assert left.index.equals(right.index)
        estimate(right-left,kind,old,new)
        x=part(c,h,s,True,small);y=part(c,k,r,True,small)
        assert x.index.equals(y.index)
        for tag,z in [('03',x.aligned),('12',~x.aligned)]:
            for m in ['event','five','lab_event','core_event','stableY_event']:
                p=x.loc[z,m];q=y.loc[z,m]
                dis.append(dict(kind=kind,old=old,new=new,arms=tag,metric=m,n=len(p),
                        old_only=(p>q).sum(),new_only=(q>p).sum(),both=(p*q).sum(),neither=((p+q)==0).sum()))
    for h in sorted(t.step.unique()):
        for s in S:estimate(part(t,h,s),'level','zero',s+str(h))
        for a,b in [('CS','CM'),('CM','CL'),('CS','CL'),('GS','GM'),('GM','CL'),('GS','CL')]:
            compare(h,h,a,b,'radius')
        for s in ['S','M']:compare(h,h,'C'+s,'G'+s,'gap')
    if set(t.step)=={2,4}:
        for s in S:compare(4,2,s,s,'step')
    save(records,'paired');save(dis,'discordance')

def times():
    g=get('growth');o=get('orientation')
    s=g.groupby(['step','setting','t'])[['area','pairs','touched','keep','core_keep','rms','rmscore','retained_D5','init_D5']].mean().reset_index()
    save(s,'contact_time')
    x=o.groupby(keys+['part','t'])[['own','other','accuracy','ok_rel','P','bonds_top','bonds_low']].mean().reset_index()
    x['own2']=x.own**2;x['other2']=x.other**2
    m=x.groupby(['step','setting','part','t']).mean(numeric_only=True).reset_index().drop(columns=['b'])
    m['rms_own']=np.sqrt(m.pop('own2'));m['rms_other']=np.sqrt(m.pop('other2'))
    save(m,'signal_time')

def match(c):
    fields='area area1024 area_mean pairs core_keep D5ret cut_own'.split()
    data=[]
    for a,z in c.groupby(keys):
        left,right=[z[z.j==j].iloc[0] for j in (0,3)]
        u=dict(zip(keys,a))
        d=left.event-right.event
        u['set']='b4' if u['b']==4 else 'b56'
        u.update(Y0=left.Y,Y3=right.Y,win=0 if d>0 else 3 if d<0 else -1,events=left.event+right.event)
        for k in fields:
            u['diff_'+k]=d*(left[k]-right[k]) if d else np.nan
        data.append(u)
    t=pd.DataFrame(data);save(t,'match')
    sums=[]
    for (h,phase),x in t.groupby(['step','set']):
        for name,z in [('all',x)]+list(x.groupby('setting')):
            mask=z.events==1
            for k in fields:
                v=z.loc[mask,'diff_'+k]
                sums.append(dict(step=h,set=phase,setting=name,n=len(z),both=(z.events==2).sum(),neither=(z.events==0).sum(),
                    discordant=mask.sum(),metric=k,ave_diff=v.mean(),**signs(v)))
    save(sums,'match_summary')

def main():
    c=get('cases').merge(get('input','')[['root','j','b','setting','sep']],on=['root','j','b','setting'],validate='many_to_one')
    if not prefix:assert len(c)==640
    c['aligned']=c.j.isin([0,3])
    summary(c);t=blocks(c);comparisons(c,t);times();match(c)
    z=get('summary')
    print(z[z.arms!='all']['step setting arms n event Y five core_event lab_event stableY_event'.split()].to_string(index=False))
if __name__=='__main__':main()
