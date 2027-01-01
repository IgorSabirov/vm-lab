import pandas as pd, numpy as np, csv, pathlib as pl,sys,json
from inputs import getsets
Z=pl.Path(sys.argv[1]).resolve()
dest=Z/'summary'
dest.mkdir(exist_ok=True)
inputs=getsets()
def dirs(k):return Z/('read2' if (Z/'read2'/k).is_dir() else 'read')/k
a=[];name_stats=[];ends=[];runs=[];witness=[];diffs=[];vtime=[]
def sone(block,rule,z,sub='all'):
 b=z[z.K>0]
 assert (b.p*b.M>=b.K*b.K).all()
 w=b[b.complete_v==b.q]; ret=b[b['T']>0]; h=b[b.p==b.finished]
 if rule not in 'BC':
    assert (b['valid']==1).all() and not b.over.any() and not b.bad.any()
    assert (w.wait==w.U-w.merges_W).all()
    assert (ret['T']==ret.n+ret.K-ret.merges_T).all()
    assert (h.seenM==h.M).all() and (h.seenK==h.K).all()
    assert (ret[ret.clean==1].R==0).all()
    assert (w[w.clean==1].signed_drift==0).all()
    assert (w.other_W==0).all() and (ret.other_T==0).all()
    assert (len(ret)+sum(b.barrier_T>=0)+sum(b.barrier_T==-1))==len(b)
    assert (len(w)+sum(b.barrier_W>=0)+sum(b.barrier_W==-1))==len(b)
 def sm(v):return int(v.sum())
 return dict(block=block,law=rule,subset=sub,splits=len(z),positive_K=len(b),G_gt_F=sm(b.p*b.M>b.K*b.K),G_eq_F=sm(b.p*b.M==b.K*b.K),complete_H=len(h),wrong_H=sm(h.M!=h.seenM),complete_T=len(ret),wrong_T_raw=sm(ret.R!=0),closed_W=len(w),wrong_W_raw=sm(w.signed_drift!=0),strict_W=sm(w.U>0),W_cross=sm(w.other_W>0),closed_clean_W=sm(w.clean==1),wrong_W_clean=sm((w.clean==1)&(w.signed_drift!=0)),wrong_corr_W=sm(w.wait!=w.U-w.merges_W) if rule not in 'BC' else None,blocked_T=sm(b.barrier_T>=0),open_T=sm(b.barrier_T==-1),blocked_W=sm(b.barrier_W>=0),open_W=sm(b.barrier_W==-1),columns=sm(b.p),tested_columns=sm(b.finished),column_errors=sm(b.bad),overshoot=sm(b.over))
for k,inp in inputs.items():
 d=dirs(k);seeds={r[0]:r[1:] for r in map(str.split,inp)}
 n0={x:len(v[1]) for x,v in seeds.items()};law={x:v[0] for x,v in seeds.items()}
 r=pd.read_csv(d/'rays.csv');r['block']=k;r['law']=r['case'].map(law)
 assert len(r)==2*len(seeds) and r.restored.eq(1).all()
 runs.append(r)
 z=pd.read_csv(Z/'stats'/(k+'.csv'))
 z['law']=z.id.map(law)
 for rule in sorted(set(law.values())):
    b=z[z.law==rule]
    a.append(sone(k,rule,b))
    if k=='moreIso':
        b0=b[b.t==0];a.append(sone(k,rule,b0,'initial'))
        assert len(b0)==10945
        for w in ['310221','321102']:
            e=b0[b0.id==next(i for i,row in seeds.items() if row[1]==w)].iloc[0]
            witness.append(dict(word=w,**dict(e)))
    if k in ['main1024A','r131','extend','moreX','main128A','main128X']:
        for (l,ray),bs in b.groupby(['id','ray']):
            if not l.startswith('fresh'):
                a.append(sone(k,rule,bs,l+'/'+str(ray)))
 for t0,y in z[(z['valid']==1)&(z.K>0)&(z.q==z.complete_v)&(z.signed_drift!=0)].groupby('ray'):
    for rr in y.iloc[:2].itertuples():diffs.append([k,seeds[rr.id][1],rr.id,t0,rr.t,rr.u,rr.v,rr.p,rr.q,rr.K,rr.M,rr.U,rr.wait,rr.merges_W])
 if k in ['extend','main1024A','moreX','r131']:
    for key,by in z[z['valid']==1].groupby(['id','ray']):
        if key[0].startswith('fresh'):continue
        for end in [32,64,128,256,512,1024,2048,4096]:
            if end>int(seeds[key[0]][2]):continue
            sub=by[(by.t<=end)&(by.K>0)]
            c=((sub['T']>0)&(sub.t+sub['T']<=end)).sum()
            bl=((sub.barrier_T>=0)&(sub.barrier_T<=end)).sum()
            vtime.append([key[0],key[1],end,len(sub),int(c),int(bl),len(sub)-c-bl])
 del z
 y=pd.read_csv(d/'heights.csv')
 assert y.shape[0]==r['T'].sum()+len(r)
 y['n0']=y['case'].map(n0);y['law']=y['case'].map(law);y['end']=y['case'].map({x:int(v[2]) for x,v in seeds.items()})
 assert (y.L2*y.n0>=y.N*y.N).all()
 assert (y.R2*y.n0>=y.N*y.N).all()
 if k in ['extra','symm']:
    l=y[y.ray==1];rr=y[y.ray==-1]
    assert np.array_equal(l[['case','t','N','L2','R2','L0','R0','occupation2']].values,rr[['case','t','N','L2','R2','L0','R0','occupation2']].values)
 if k=='extra':
    for point in (1,3,5,8,16,32,64):
       yy=y[(y['case']=='x62')&(y.t==point)]
       ends+=yy.to_dict('records')
 if k in ['extend','r131','moreX','main1024A','symm','main128A','main128D','main128X']:
    ends+=y[(~y['case'].str.startswith('fresh'))&(y.t.isin([0,1,8,32,64,128,256,512,1024,2048,4096]))].to_dict('records')
 for rule,sub in y.groupby('law'):
    term=sub[sub.t==sub.end]
    name_stats.append(dict(block=k,law=rule,frames=len(sub),strict=int((sub.L2*sub.n0>sub.N*sub.N).sum()),lr_diff=int((sub.L2!=sub.R2).sum()),ends=len(term),strict_ends=int((term.L2*term.n0>term.N*term.N).sum())))
 del y
def emit(df,name):
 df.to_csv(dest/(name+'.csv'),index=False,float_format='%.13g')
emit(pd.DataFrame(a),'ladders')
e=pd.DataFrame(ends)
e['F']=e.N/e.n0;e['G']=e.L2/e.N;e['delta']=e.G-e.F;e['Gright']=e.R2/e.N
emit(e,'checkpoints')
emit(pd.DataFrame(witness),'witness')
emit(pd.DataFrame(diffs,columns='block word id ray t u v p q K M W measured M_in'.split()),'residuals')
emit(pd.DataFrame(vtime,columns='case ray end positive_K closed_T blocked_T censored_T'.split()),'window')
emit(pd.DataFrame(name_stats),'names')
s=pd.concat(runs,ignore_index=True)
emit(s.groupby(['block','law'],as_index=False).agg(rays=('ray','size'),events=('events','sum'),restored=('restored','sum'),peak=('peak','max'),visits=('visits','sum')),'runs')
print('TOTAL:',len(s)//2,len(s),int(s.events.sum()),sum(i['frames'] for i in name_stats))
