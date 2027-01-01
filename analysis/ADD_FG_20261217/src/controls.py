"""Recompute controls directly from tag, position and event tables."""
import pandas as pd, sys, json, csv, collections
from pathlib import Path
from inputs import getsets
Z=Path(sys.argv[1]).resolve()
dest=Z/'summary'
def directory(k):return Z/('read2' if (Z/'read2'/k).is_dir() else 'read')/k
inputs=getsets()
def emit(df,name):df.to_csv(dest/(name+'.csv'),index=False,float_format='%.13g')
def packed(v):return ' '.join(map(str,v))
D=pd.read_csv(dest/'matched.csv',dtype={'word':str})
pairs=collections.Counter()
for j,g in D.groupby('pair'):
    a,b=(s for _,s in g.iterrows())
    assert [int(x,16)&14 for x in a.word]==[int(x,16)&14 for x in b.word]
    if a['T']>0 and b['T']>0:
        assert a['T']==b['T'] and b.wait-a.wait==1
        pairs[f'W={a.wait},{b.wait}']+=1
    else:
        assert all((r['T']>0 or r.barrier_T>=0) for r in (a,b))
        pairs['blocked='+str(int(a['T']<0)+int(b['T']<0))]+=1
sample=[]
for k in ['moreMatch','moreScale','moreFlat']:
    folder=directory(k)
    S=pd.read_csv(Z/'stats'/(k+'.csv'))
    S=S[(S.t==0)&(S.ray==1)&(S.u==1)].set_index('id')
    Ev=pd.read_csv(folder/'events.csv')
    Ev=Ev[(Ev.ray==1)&(Ev.tag1==1)&(Ev.t>0)&(Ev.kind==3)]
    strings={r[0]:r[2] for r in map(str.split,inputs[k])}
    for row in csv.DictReader(open(folder/'tokens.csv')):
        key=row['case']
        if row['t']!='0' or row['ray']!='1' or (k=='moreMatch' and key not in ['test6','test7']):continue
        n=int(row['N']); ids=list(map(int,row['ordered'].split())); loc=list(map(int,row['positions'].split()))
        assert ids[:2]==[-2,1] and loc[:2]==[0,0]
        e=Ev[Ev['case']==key].groupby('tag2').t.min().to_dict()
        h=[]; dist=[]; ts=[]
        for i,pos in zip(ids[2:],loc[2:]):
            if i<0:dist.append(n-pos);ts.append(int(e[-i]))
            else:h.append(len(dist))
        r=S.loc[key];T=e[2];w=sum(ts)-sum(dist)
        delays=[T-n]+[t-d for t,d in zip(ts,dist)]
        assert r['T']==T and w==r.wait and r.merges_T==r.merges_W==0
        assert delays==[sum(max(m-j,0) for m in h) for j in range(len(dist)+1)]
        tails=[len(h)]+[a-b for a,b in zip(delays,delays[1:])]+[0]
        recon=[i for i,(a,b) in enumerate(zip(tails,tails[1:])) for _ in range(a-b)]
        assert recon==h
        if k=='moreScale':
            flag=int(key[-1])
            assert T==n+2 and ts==[6+flag,2] and w==flag
        sample.append([k,key,n,strings[key],packed(h),r.K/r.p,r.M/r.K,packed(dist),packed(ts),packed(delays[1:]),w,T,packed(recon)])
assert len(sample)==12
emit(pd.DataFrame(sample,columns='block id N word heights F G distances meetings delays W T reconstructed'.split()),'controls')
sy=pd.read_csv(Z/'stats'/'extra.csv')
emit(sy[(sy.id=='x118')&(sy.t==3)],'symmetric_contact')
statistics=[]
for k,rows in inputs.items():
    z=pd.read_csv(Z/'stats'/(k+'.csv'))
    law={r[0]:r[1] for r in map(str.split,rows)}
    z=z[(z.valid==1)&(z.K>0)&(z.complete_v==z.q)].copy()
    z['law']=z.id.map(law)
    for l,f in z.groupby('law'):
        statistics.append([k,l,len(f),int(f.q.sum()),int((f['T']>0).sum()),int(f.loc[f['T']>0,'q'].sum())])
counts=pd.DataFrame(statistics,columns='block law W_complete individual_times T_complete individual_with_T'.split())
emit(counts,'individual')
info=dict(matched=dict(sorted(pairs.items())),samples=len(sample),by_law=counts.groupby('law').sum(numeric_only=True).to_dict(orient='index'))
print(info);(dest/'controls.json').write_text(json.dumps(info,indent=2)+'\n')
